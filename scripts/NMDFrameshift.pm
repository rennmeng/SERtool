package NMDFrameshift;

use strict;
use warnings;
use Bio::EnsEMBL::Variation::Utils::BaseVepPlugin;
use Bio::Seq;

use base qw(Bio::EnsEMBL::Variation::Utils::BaseVepPlugin);

sub version { return '4.0'; }
sub feature_types { return ['Transcript']; }
sub variant_feature_types { return ['VariationFeature']; }

sub get_header_info {
    return {
        WildtypeCDS       => "Reference CDS (from start to native stop codon)",
        WildtypeProtein   => "Reference protein sequence (stop excluded)",
        MutantCDS         => "Alternative CDS (to first new in-frame stop, inclusive)",
        MutantProtein     => "Alternative protein sequence (truncated at new stop)",
        NMDEscape         => "NMD escape prediction, identical to the SERtool Python pipeline (scripts/nmdframeshift.py): NMDER1 (stop within the first 150 nt of the CDS), NMDER2 (exon > 400 nt and stop > 400 nt from the exon 3' end), NMDER3 (stop in the last exon or within the last 50 nt of the penultimate exon), NMD_target (NMD-sensitive), Express (no new termination codon, or start-lost)",
    };
}

sub run {
    my ($self, $tva) = @_;
    my @ocs = @{ $tva->get_all_OverlapConsequences || [] };

    return {} unless grep { $_->SO_term eq 'frameshift_variant' } @ocs;
    return {} if grep { $_->SO_term =~ /splice/ } @ocs;

    my $tv = $tva->transcript_variation;
    my $tr = $tv->transcript;

    my $codon_table = _get_codon_table($tr);

    my $wt_cds = defined($tr->{_variation_effect_feature_cache})
               ? $tr->{_variation_effect_feature_cache}->{translateable_seq}
               : $tr->translateable_seq;

    return {} unless defined $wt_cds && length($wt_cds) > 0;
    $wt_cds =~ s/\-//g;
    return {} if $wt_cds eq '';

    my $wt_seq_obj = Bio::Seq->new(-seq => $wt_cds, -moltype => 'dna');
    my $wt_protein = $wt_seq_obj->translate(undef, undef, 0, $codon_table)->seq();
    $wt_protein =~ s/\*.*//;

    my $cds_start = $tv->cds_start // 0;
    my $cds_end   = $tv->cds_end   // 0;

    my $cds_len = length($wt_cds);
    $cds_start = $cds_start < 1 ? 1 : $cds_start;
    $cds_end   = $cds_end > $cds_len ? $cds_len : $cds_end;

    my $head = ($cds_start > 1) ? substr($wt_cds, 0, $cds_start - 1) : '';
    my $tail = ($cds_end < $cds_len) ? substr($wt_cds, $cds_end) : '';

    my $mutation = $tva->feature_seq // '';
    $mutation =~ s/\-//g;

    my $mut_cds_core = $head . $mutation . $tail;
    return {} if !defined($mut_cds_core) || $mut_cds_core eq '';

    my $utr3_seq = "";
    if (my $utr3 = $tr->three_prime_utr) {
        $utr3_seq = ($utr3->seq() // '');
        $utr3_seq =~ s/\-//g;
    }

    my $full_mutant_dna = $mut_cds_core . $utr3_seq;

    my $mut_seq_obj = Bio::Seq->new(-seq => $full_mutant_dna, -moltype => 'dna');
    my $mut_protein_full = $mut_seq_obj->translate(undef, undef, 0, $codon_table)->seq();

    # 0-based amino-acid index of the first stop in the alternative protein
    my $stop_pos = index($mut_protein_full, '*');

    my $mut_cds = $mut_cds_core;
    my $mut_protein = $mut_protein_full;
    $mut_protein =~ s/\*$//;

    if ($stop_pos != -1) {
        $mut_cds = substr($full_mutant_dna, 0, $stop_pos * 3 + 3);
        $mut_protein = substr($mut_protein_full, 0, $stop_pos);
    }

    # ------------------------------------------------------------------
    # NMD classification — mirrors scripts/nmdframeshift.py exactly:
    #   - the alternative stop codon is mapped back onto the reference
    #     transcript with the net length change of the variant applied;
    #   - a stop at the native stop position (or no stop at all) is Express;
    #   - start-lost frameshifts are Express (HGVS p.Met1?, no substrate);
    #   - otherwise the mapped position classifies as NMDER1/2/3 or
    #     NMD_target by exon position.
    # ------------------------------------------------------------------
    my $nmd_escape;
    if ($stop_pos == -1) {
        $nmd_escape = 'Express';
    }
    elsif (_is_start_lost($tva, $wt_cds, $cds_start, $full_mutant_dna)) {
        $nmd_escape = 'Express';
    }
    else {
        $nmd_escape = _classify_nmd($tr, $wt_cds, $wt_protein, $tva,
                                    $cds_start, $cds_end, $stop_pos);
    }

    return {
        WildtypeCDS       => $wt_cds,
        WildtypeProtein   => $wt_protein,
        MutantCDS         => $mut_cds,
        MutantProtein     => $mut_protein,
        NMDEscape         => $nmd_escape,
    };
}

# ---------------------------------------------------------------------------
# Start-lost detection (mirrors nmdframeshift.py convert()).
# A frameshift that removes or alters the translation initiation codon cannot
# be predicted at the protein level (HGVS p.Met1?) and has no NMD substrate.
# ---------------------------------------------------------------------------
sub _is_start_lost {
    my ($tva, $wt_cds, $cds_start, $full_mutant_dna) = @_;

    my $ref_a = $tva->feature_seq // '';
    my $alt_a = $tva->variation_feature_seq // '';
    $ref_a =~ s/\-//g;
    $alt_a =~ s/\-//g;

    my $wt_start  = uc substr($wt_cds, 0, 3);
    my $mut_start = uc substr($full_mutant_dna, 0, 3);

    if ($ref_a ne '' && $alt_a eq '') {
        # deletion: even removing a tandem start-codon base loses the start
        return ($cds_start <= 3) ? 1 : 0;
    }
    if ($ref_a eq '' && $alt_a ne '') {
        # insertion / duplication: matters only when it splits the start codon
        my $n = $cds_start - 1;      # insertion occurs after CDS base n
        return ($n <= 2 && $mut_start ne $wt_start) ? 1 : 0;
    }
    # substitution / delins
    return ($cds_start <= 3 && $mut_start ne $wt_start) ? 1 : 0;
}

# ---------------------------------------------------------------------------
# NMD escape classification (mirrors nmdframeshift.py classify_nmd()).
# ---------------------------------------------------------------------------
sub _classify_nmd {
    my ($tr, $wt_cds, $wt_protein, $tva, $cds_start, $cds_end, $stop_pos) = @_;

    # ---- variant geometry: net length change and the variant region ----
    my $ref_a = $tva->feature_seq // '';
    my $alt_a = $tva->variation_feature_seq // '';
    $ref_a =~ s/\-//g;
    $alt_a =~ s/\-//g;

    my $net = length($alt_a) - length($ref_a);
    my ($variant_start, $region_start, $region_len) = ($cds_start, 0, 0);
    my $is_dup = 0;
    my $dup_pos1 = 0;

    if ($ref_a eq '' && $alt_a ne '') {
        # insertion (possibly a duplication of the preceding bases)
        my $k = length($alt_a);
        my $n = $cds_start - 1;          # insertion occurs after CDS base n
        if ($n - $k >= 0 && substr($wt_cds, $n - $k, $k) eq $alt_a) {
            # duplication: Python dup branch (pos1 / pos2 + 1 semantics)
            $is_dup        = 1;
            $dup_pos1      = $n - $k + 1;
            $variant_start = $n + 1;
            $region_start  = $variant_start;
            $region_len    = $k;
        }
        else {
            # insertion: Python ins branch (variant_start = pos1 + 1)
            $variant_start = $cds_start;
            $region_start  = $variant_start;
            $region_len    = $k;
        }
    }
    elsif ($ref_a ne '' && $alt_a eq '') {
        # pure deletion (region is empty)
        $variant_start = $cds_start;
        $region_len    = 0;
    }
    else {
        # substitution / delins / MNV
        $variant_start = $cds_start;
        $region_start  = $cds_start;
        $region_len    = length($alt_a);
    }

    # ---- map the stop codon back onto the reference transcript ----
    my $mut_stop_nt = $stop_pos * 3 + 1;     # first nt of the stop codon (mutant CDS)
    my $ref_cds_pos;
    if ($mut_stop_nt < $variant_start) {
        $ref_cds_pos = $mut_stop_nt;         # stop starts before the variant
    }
    elsif ($mut_stop_nt < $variant_start + $region_len) {
        if ($is_dup) {
            # PTC inside the duplicated stretch maps back to the copied position
            $ref_cds_pos = $dup_pos1 + ($mut_stop_nt - $variant_start);
        }
        else {
            # inserted bases have no reference position; use the variant start
            $ref_cds_pos = $region_start;
        }
    }
    else {
        $ref_cds_pos = $mut_stop_nt - $net;  # downstream: undo the net change
    }
    $ref_cds_pos = 1 if $ref_cds_pos < 1;

    # ---- transcript coordinate system ----
    my $strand = $tr->strand;
    my @exons = sort { $strand == 1 ? $a->start <=> $b->start : $b->start <=> $a->start }
                @{ $tr->get_all_Exons };

    my $five_utr_len = _five_utr_len($tr, \@exons);
    my $total_len = 0;
    $total_len += $_->length for @exons;

    # transcript coordinate of the first base of the mapped stop codon
    my $cdna_stop_pos = $five_utr_len + $ref_cds_pos;
    $cdna_stop_pos = 1 if $cdna_stop_pos < 1;

    # transcript coordinate of the first base of the native stop codon
    my $wt_stop_idx = index($wt_protein, '*');   # -1 when the protein has no stop
    my $native_stop_cdna;
    if ($wt_stop_idx != -1) {
        $native_stop_cdna = $five_utr_len + $wt_stop_idx * 3;
    }
    else {
        my $keep = length($wt_cds) - 3;
        $keep = 0 if $keep < 0;
        $native_stop_cdna = $five_utr_len + $keep;
    }

    # ---- relation of the alternative stop to the native stop ----
    my $relation = 'premature';
    if ($cdna_stop_pos == $native_stop_cdna) {
        $relation = 'native';
    }
    elsif ($cdna_stop_pos > $native_stop_cdna) {
        $relation = 'downstream';
    }

    # a stop at the native position means no new termination codon was created
    return 'Express' if $relation eq 'native';

    return 'NMDER1' if $stop_pos < 50;

    return 'NMD_target' if $cdna_stop_pos > $total_len;

    # ---- locate the exon containing the mapped stop codon ----
    my $current_transcript_pos = 1;
    my $ptc_genomic_pos;
    my $ptc_exon;
    my $ptc_exon_index = -1;
    for my $i (0 .. $#exons) {
        my $exon = $exons[$i];
        my $len = $exon->length;
        my $s = $current_transcript_pos;
        my $e = $current_transcript_pos + $len - 1;
        if ($cdna_stop_pos >= $s && $cdna_stop_pos <= $e) {
            $ptc_exon = $exon;
            $ptc_exon_index = $i;
            my $off = $cdna_stop_pos - $s;
            $ptc_genomic_pos = $strand == 1 ? $exon->start + $off : $exon->end - $off;
            last;
        }
        $current_transcript_pos += $len;
    }

    return 'NMD_target' unless defined $ptc_genomic_pos;

    my $num_exons = scalar @exons;

    # distal rules take precedence over the long-exon rule
    return 'NMDER3' if $ptc_exon_index == $num_exons - 1;

    if ($num_exons >= 2 && $ptc_exon_index == $num_exons - 2) {
        my $dist_to_donor = $strand == 1
            ? $ptc_exon->end - $ptc_genomic_pos
            : $ptc_genomic_pos - $ptc_exon->start;
        return 'NMDER3' if $dist_to_donor <= 50;
    }

    if ($ptc_exon->length > 400) {
        my $dist_to_donor = $strand == 1
            ? $ptc_exon->end - $ptc_genomic_pos
            : $ptc_genomic_pos - $ptc_exon->start;
        return 'NMDER2' if $dist_to_donor > 400;
    }

    return 'NMD_target';
}

# transcript-coordinate offset of the CDS start (length of the 5' UTR)
sub _five_utr_len {
    my ($tr, $exons) = @_;
    my $five_utr_len = 0;
    my $crs = $tr->coding_region_start;
    my $cre = $tr->coding_region_end;
    return 0 unless defined $crs && defined $cre;
    my $strand = $tr->strand;
    if ($strand == 1) {
        foreach my $exon (@$exons) {
            if ($exon->end < $crs) {
                $five_utr_len += $exon->length;
            }
            elsif ($exon->start < $crs && $crs <= $exon->end) {
                $five_utr_len += $crs - $exon->start;
                last;
            }
        }
    }
    else {
        foreach my $exon (@$exons) {
            if ($exon->start > $cre) {
                $five_utr_len += $exon->length;
            }
            elsif ($exon->start <= $cre && $cre < $exon->end) {
                $five_utr_len += $exon->end - $cre;
                last;
            }
        }
    }
    return $five_utr_len;
}

sub _get_codon_table {
    my $tr = shift;
    my $codon_table = 1;
    if (defined($tr->{_variation_effect_feature_cache})) {
        $codon_table = $tr->{_variation_effect_feature_cache}->{codon_table} || 1;
    } else {
        my ($attrib) = @{$tr->slice->get_all_Attributes('codon_table')};
        $codon_table = $attrib ? $attrib->value || 1 : 1;
    }
    return $codon_table;
}

1;

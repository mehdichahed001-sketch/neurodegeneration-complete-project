import gzip

import pytest

from seismic_ts2.common_coverage import audit


def test_common_denominator_precedes_reference_and_audits_duplicate_rows(tmp_path):
    raw = tmp_path / "pd.tsv.gz"
    with gzip.open(raw, "wt") as handle:
        handle.write("chromosome\tbase_pair_location\teffect_allele\tother_allele\t"
                     "effect_allele_frequency\trsid\tp_value\tbeta\tstandard_error\tN_cases\tN_controls\n")
        for chrom, pos, a, b, eaf, rsid, p in [
            (1, 100, "A", "C", ".02", "rs1", "5e-9"),
            (1, 101, "A", "G", ".99", "rs2", ".5"),
            (1, 102, "A", "G", ".01", "rs3", ".5"),
            (1, 103, "A", "G", "NA", "rs4", ".5"),
            (1, 104, "A", "C", ".6", "rs5", ".5"),
            (1, 104, "C", "A", ".4", "rs6", ".5"),
            (1, 105, "A", "G", ".5", "NA", ".5"),
            (1, 106, "A", "G", ".5", "rs9", ".02"),
            (1, 107, "A", "T", ".5", "rs9", ".5"),
            (1, 108, "A", "T", ".5", "rs10", ".5"),
            (2, 109, "A", "T", ".5", "rs11", ".5"),
        ]:
            handle.write(f"{chrom}\t{pos}\t{a}\t{b}\t{eaf}\t{rsid}\t{p}\t1\t1\t10\t50\n")
    bim = tmp_path / "panel.bim"
    bim.write_text("1 rs1 0 100 A C\n1 rs2 0 101 A G\n1 rs9 0 106 A G\n1 rs11 0 109 A T\n")
    genes = tmp_path / "gene.loc"
    genes.write_text("7\t1\t100\t101\t+\tGENE\n")
    qc, intervals, loci = audit(raw, "PD_nalls2019", 100, bim, genes, [0, 0], .01, .2)
    assert qc["input_rows"] == 11
    assert qc["raw_qc_counts_overlap"]["missing_frequency"] == 1
    assert qc["excluded_sequentially"]["duplicate_variant_rows"] == 2
    assert qc["excluded_sequentially"]["maf_at_or_below_cutoff"] == 2
    assert qc["eligible_common"] == 6
    assert qc["unmatched_reasons"] == {
        "missing_rsid": 1, "repeated_release_rsid": 2, "no_exact_reference_rsid": 1,
        "repeated_reference_rsid": 0, "chromosome_disagreement": 1,
    }
    assert qc["unmatched_fraction"] == pytest.approx(5 / 6)
    assert qc["status"] == "blocked"
    assert intervals.loc[0, ["eur_bim_snps", "all_frequency_exact_snps", "common_exact_snps"]].tolist() == [2, 2, 1]
    assert loci is None

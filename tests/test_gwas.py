import gzip

import numpy as np
import pytest

from seismic_ts2.gwas import harmonize, ld_coverage


def test_magma_input(tmp_path):
    source = tmp_path / "gwas.tsv.gz"
    with gzip.open(source, "wt") as handle:
        handle.write("rsid\tp_value\tbeta\tstandard_error\tN_cases\tN_controls\tINFO\n")
        for snp in range(1, 21):
            p, beta, info = ("0", 60, 1) if snp == 2 else (".35", 1, 1)
            handle.write(f"rs{snp}\t{p}\t{beta}\t1\t{snp}\t100\t{info}\n")
        handle.write("rs1\t.5\t1\t1\t1\t100\t1\n")
        handle.write("rs21\t.5\t1\t1\t1\t100\t.4\n")
    report = {}
    table = harmonize(source, "PD_nalls2019", 1e-300, 150, report, chunksize=5)
    assert table["SNP"].is_unique
    assert table["P"].between(1e-300, 1).all()
    assert table.loc[table["SNP"] == 2, "P"].item() == 1e-300
    np.testing.assert_array_equal(table["N"], table["SNP"] + 100)
    assert report["snps"]["input"] == 22
    assert report["snps"]["output"] == 19
    assert report["snps"]["duplicates"] == 2
    assert report["snps"]["info_below_0_8_or_missing"] == 1
    assert report["snps"]["zero_p_recomputed"] == report["snps"]["p_floored"] == 1


def test_ambiguous_effective_n_blocks_preparation(tmp_path):
    source = tmp_path / "als.tsv.gz"
    with gzip.open(source, "wt") as handle:
        handle.write("rsid\tp_value\tbeta\tstandard_error\tN_effective\n")
        for snp in range(1, 11):
            n = "NA" if snp == 3 else "42.5"
            handle.write(f"rs{snp}\t.1\t1\t1\t{n}\n")
    report = {}
    with pytest.raises(ValueError, match="ambiguous sample sizes"):
        harmonize(source, "ALS_vanrheenen2021_EUR_original", 1e-300, 150, report)
    assert report["sample_size"]["min"] == report["sample_size"]["max"] == 42.5
    assert report["snps"]["invalid_n"] == 1


def test_ld_overlap_counts_direct_and_synonym_candidates(tmp_path):
    table = tmp_path / "trait.pval"
    table.write_text("SNP\tP\tN\nrs10\t.5\t100\nrs20\t.5\t100\nrs30\t.5\t100\n")
    bim = tmp_path / "ref.bim"
    bim.write_text("1\trs10\t0\t100\tA\tG\n1\trs200\t0\t200\tA\tG\n")
    synonyms = tmp_path / "ref.synonyms"
    synonyms.write_text("# PREFIX = rs\n# DBSNP = 154\n20 200\n30 300\n")
    assert ld_coverage(table, bim, synonyms) == {
        "prepared": 3, "direct": 1, "synonym_candidates": 1, "unmatched": 1,
    }

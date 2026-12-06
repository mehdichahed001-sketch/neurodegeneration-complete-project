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


def test_pd_coverage_preserves_denominator_and_rejects_collisions(tmp_path):
    from seismic_ts2.pd_coverage import audit

    variants = [
        (1000, 100, "G", "A"), (101, 110, "C", "T"), (102, 120, "C", "T"),
        (201, 200, "A", "G"), (202, 110, "C", "T"), (401, 400, "G", "T"),
        (502, 500, "A", "C"), (503, 500, "C", "A"), (602, 600, "G", "A"),
        (803, 800, "C", "A"), (901, 100, "A", "G"), (902, 900, "G", "GA"),
        (903, 901, "A", "G"),
    ]
    raw = tmp_path / "source.tsv.gz"
    with gzip.open(raw, "wt") as handle:
        handle.write("chromosome\tbase_pair_location\teffect_allele\tother_allele\trsid\n")
        for snp, pos, a, b in variants:
            handle.write(f"1\t{pos}\t{a}\t{b}\trs{snp}\n")
        handle.write("1\t950\tC\tT\tmissing\n")
    prepared = tmp_path / "prepared.pval"
    prepared.write_text("SNP P N\n" + "".join(f"rs{snp} .5 100\n" for snp, *_ in variants))
    bim = tmp_path / "ref.bim"
    bim.write_text(
        "1 rs1000 0 100 A G\n1 rs101 0 110 T C\n1 rs102 0 120 C T\n"
        "1 rs102 0 121 A C\n1 rs200 0 200 A G\n1 rs400 0 450 A C\n"
        "1 rs500 0 500 C A\n1 rs600 0 600 G A\n1 rs601 0 600 G A\n1 rs800 0 800 G T\n"
    )
    synonyms = tmp_path / "ref.synonyms"
    synonyms.write_text("# PREFIX = rs\n# DBSNP = 154\n201 200\n202 101\n")
    lift = tmp_path / "liftOver"
    lift.write_text(
        '#!/bin/sh\n'
        'if [ "$3" = forward ]; then\n'
        '  awk -v OFS="\t" \'$2 == 399 {$2=449; $3=450; $6="-"} {print}\' "$2" > "$4"\n'
        'else\n'
        '  awk -v OFS="\t" \'$2 == 449 {$2=399; $3=400; $6="+"} {print}\' "$2" > "$4"\n'
        'fi\n'
        ': > "$5"\n'
    )
    lift.chmod(0o755)
    report = {"snps": {"input": len(variants) + 1}, "coordinate_inputs": {}}
    audit(raw, prepared, bim, synonyms, lift, "forward", "reverse", tmp_path, report)
    assert report["exact_positive_controls"] == {"recovered_exact_target": 1}
    snps = report["snps"]
    assert snps["input"] == 14
    assert snps["dropped_at_harmonization"] == 1
    assert snps["exact_unique"] == 2
    assert snps["ambiguous_exact_id"] == 1
    assert snps["synonyms"] == {"with_reference_candidate": 2, "accepted": 1, "target_already_claimed": 1}
    assert snps["coordinate_outcomes"] == {
        "accepted": 1, "query_collision": 2, "multiple_allele_matches": 1, "allele_mismatch": 1,
        "target_already_claimed": 1, "unsupported_source_variant": 1, "no_reference_position": 1,
    }
    assert snps["final_unmatched"] == 10
    assert snps["loss_fraction"] == pytest.approx(10 / 14)

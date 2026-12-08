import gzip

import numpy as np
import pandas as pd
import pytest

from seismic_ts2.common_coverage import audit, exact_matches, read_panel


def test_exact_matches_distinguishes_missing_repeated_and_discordant_ids(tmp_path):
    bim = tmp_path / "panel.bim"
    bim.write_text("1 rs5 0 100 A C\n1 rs1 0 101 A G\n2 rs5 0 102 A G\n2 rs9 0 103 A T\n")
    panel = read_panel(bim)
    data = pd.DataFrame({"rsid": [0, 1, 3, 5, 9, 10, 1], "chrom": [1, 1, 1, 1, 1, 2, 1]})
    repeated = np.array([False, False, False, False, False, False, True])
    aligned, reasons = exact_matches(data, panel, repeated)
    assert aligned.tolist() == [-1, 1, -1, -1, -1, -1, -1]
    assert {name: np.flatnonzero(mask).tolist() for name, mask in reasons} == {
        "missing_rsid": [0],
        "repeated_release_rsid": [6],
        "no_exact_reference_rsid": [0, 2, 5],
        "repeated_reference_rsid": [3],
        "chromosome_disagreement": [4],
    }
    aligned, reasons = exact_matches(data, panel[:0], repeated)
    assert (aligned == -1).all()
    assert dict(reasons)["no_exact_reference_rsid"].all()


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
    candidate = tmp_path / "candidate.tsv"
    qc, intervals, loci = audit(raw, "PD_nalls2019", 100, bim, genes, [0, 0], .01, .2,
                                candidate_path=candidate)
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
    assert candidate.read_text().splitlines() == ["SNP\tP\tN", "rs1\t5e-09\t60.0"]
    assert qc["magma_candidate"]["snps"] == 1
    assert qc["magma_candidate"]["n_min"] == qc["magma_candidate"]["n_max"] == 60
    assert loci is None


@pytest.mark.parametrize("unmatched,should_pass", [(1, True), (2, False)])
def test_primary_input_applies_inclusive_loss_limit(tmp_path, unmatched, should_pass):
    import hashlib
    import json
    import runpy
    from pathlib import Path
    from types import SimpleNamespace

    trait = "PD_nalls2019"
    matched = 5 - unmatched
    source = tmp_path / "candidate.tsv"
    source.write_text("SNP\tP\tN\n" + "".join(f"rs{i}\t0.5\t100\n" for i in range(1, matched + 1)))
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    audit = tmp_path / "audit.json"
    audit.write_text(json.dumps({
        "trait": trait, "accession": "GCST009325", "ancestry": "EUR", "build": "GRCh38",
        "status": "coverage_below_threshold" if should_pass else "blocked",
        "eligible_common": 5, "exact_matches": matched, "unmatched_common": unmatched,
        "magma_candidate": {"snps": matched, "sha256": digest, "n_below_magma_minimum": 0},
        "sample_size": {"fields": ["N_cases", "N_controls"]},
        "raw_qc_counts_overlap": {"invalid_n": 0}, "input_rows": 10,
        "maf_strictly_greater_than": .01, "max_unmatched_fraction": .2,
        "unmatched_fraction": unmatched / 5,
    }))
    product = tmp_path / "primary.pval"
    log = tmp_path / "qc.json"
    caller = SimpleNamespace(
        config={"common_variant_diagnostic": {"maf_min_exclusive": .01, "max_unmatched_fraction": .2},
                "traits": {trait: {"input_key": trait, "accession": "GCST009325", "ancestry": "EUR"}}},
        input=SimpleNamespace(qc=audit, candidate=source),
        output=SimpleNamespace(pval=product, qc=tmp_path / "primary.json"),
        wildcards=SimpleNamespace(trait=trait),
        log=[log],
    )
    script = Path(__file__).resolve().parents[1] / "workflow/scripts/prepare_primary_magma_input.py"
    if should_pass:
        runpy.run_path(str(script), init_globals={"snakemake": caller})
        assert product.read_bytes() == source.read_bytes()
        assert json.loads(log.read_text())["status"] == "input_qc_passed"
    else:
        with pytest.raises(ValueError, match="failed common-variant EUR reference coverage"):
            runpy.run_path(str(script), init_globals={"snakemake": caller})
        assert not product.exists()
        assert json.loads(log.read_text())["snps"]["primary_input"] == 0

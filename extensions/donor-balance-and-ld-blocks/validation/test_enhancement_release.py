"""Acceptance checks on the published enhancement artifacts."""
import hashlib
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
import yaml
from statsmodels.stats.multitest import multipletests

from common import DESIGN, DATA, OUT, load, sha, tsv
from seismic_ts2.commit_ids import remap_commit

CFG = yaml.safe_load((DESIGN / "models.yaml").read_text())
ALPHA = CFG["shared"]["alpha"]
TRAITS = CFG["endpoints"]


def assert_bh(table):
    observed = table.p.notna()
    q = multipletests(table.p.fillna(1), alpha=ALPHA, method="fdr_bh")[1]
    np.testing.assert_allclose(table.q[observed], q[observed], atol=0, rtol=1e-12)
    assert table.q[~observed].isna().all()


def test_provenance_and_output_checksums(tmp_path):
    run = load(OUT / "qc/provenance.json")
    assert run["design_commit"].startswith("3cc9a8e")
    assert run["release_refs"] == CFG["release_refs"]
    assert run["models_sha256"] == sha(DESIGN / "models.yaml")
    for ledger in [OUT / "checksums.sha256", Path("results/gwas-extension/checksums.sha256")]:
        for row in ledger.read_text().splitlines():
            digest, path = row.split(maxsplit=1)
            assert digest == sha(path)
    for path, digest in run["code_sha256"].items():
        current = sha(path)
        if path == (DESIGN / "publication.py").as_posix() and current != digest:
            # The submission redraws these figures. Check both renderer versions.
            archived = subprocess.check_output(["git", "show", f"{remap_commit(run['implementation_commit'])}:{path}"])
            assert hashlib.sha256(archived).hexdigest() == digest
            package = {name: value for value, name in
                       (line.split(maxsplit=1) for line in Path("PACKAGE-MANIFEST.sha256").read_text().splitlines())}
            assert package["extensions/donor-balance-and-ld-blocks/publication.py"] == current
        else:
            assert digest == current


def test_ld_block_completion_and_refits():
    for trait in TRAITS:
        root = OUT / "ld"
        members = tsv(root / f"{trait}.genes.tsv")
        gate = load(OUT / f"qc/ld/{trait}.gate.json")
        assert gate["passed"]
        for name, check in gate["direct_refits"].items():
            if name in {"first_chr1", "HTT", "APOE"} and check["block"] in set(members.block):
                assert check["status"] == "passed" and check["labels"] == 147
                assert check["max_beta_delta"] <= 1e-10
        assert members.entrez.is_unique
        cases = pd.read_parquet(root / f"{trait}.parquet")
        assert cases.shape[0] == members.block.nunique() * 147
        assert not cases.duplicated(["block", "cell_type"]).any()
        assert not {"p", "q", "fdr"} & set(cases.columns)
        n = members.groupby("block").size()
        np.testing.assert_array_equal(cases.genes_removed, cases.block.map(n))
        np.testing.assert_allclose(cases.standardized_change,
                                   (cases.beta_full - cases.beta_deleted) / cases.se_full,
                                   atol=1e-14, rtol=1e-13)
        actual_flags = cases.standardized_change.abs().ge(CFG["ld_block_influence"]["descriptive_flag_absolute_effect_at_least"])
        assert cases.flagged.eq(actual_flags).all()


def test_conditional_magma_full_fixed_family():
    table = tsv(OUT / "conditional_magma.tsv")
    assert table.family_slots.eq(36).all() and len(table) == 36
    expected = {(a, b) for pair in CFG["conditional_magma"]["reciprocal_pairs"]
                for a, b in (pair, pair[::-1])}
    assert load(OUT / "qc/magma_smoke.json")["passed"]
    for trait, family in table.groupby("trait"):
        baseline = load(OUT / f"qc/magma/{trait}.baseline.json")
        assert baseline["passed"]
        assert len(family) == 6 and set(zip(family.target, family.comparator)) == expected
        for row in family.itertuples():
            if row.status != "estimated":
                assert pd.isna(row.p) and pd.isna(row.q) and isinstance(row.reason, str)
                continue
            path = DATA / f"magma/{trait}/contrast_{row.contrast:02}.gsa.out"
            raw = pd.read_csv(path, sep=r"\s+", comment="#").iloc[0]
            assert raw.VARIABLE == "target_spec" and raw.NGENES == row.n_genes
            np.testing.assert_allclose([row.beta, row.se, row.p], [raw.BETA, raw.SE, raw.P], atol=0, rtol=1e-13)
    assert_bh(table)


def test_donor_control_gate_and_family_scope():
    control = tsv(OUT / "donor/controls.tsv")
    atlas_qc = load(OUT / "qc/donor_equivalence.json")
    gate = load(OUT / "qc/donor_controls.json")
    assert atlas_qc["passed"] and atlas_qc["max_donor_delta"] <= 1e-10
    for setting in ("cells", "donors", "genes", "eligible_labels"):
        assert atlas_qc[setting] > 0
    assert len(control) == 294
    passed = []
    for name, target in CFG["donor_balanced_seismic"]["control_families"].items():
        table = control.loc[control.trait.eq(name)]
        assert len(table) == 147 and table.cell_type.is_unique
        assert_bh(table)
        row = table.loc[table.cell_type.eq(target)].iloc[0]
        passed.append(row.beta > 0 and row.q < ALPHA)
    assert gate["passed"] == all(passed)
    for trait in TRAITS:
        table = tsv(OUT / f"donor/{trait}.tsv")
        status = load(OUT / f"qc/donor/{trait}.json")
        assert status["passed"] == gate["passed"]
        if gate["passed"]:
            assert table.cell_type.nunique() == len(table) == status["tests"] == 147
            assert_bh(table)
        else:
            assert table.empty and status["tests"] == 0

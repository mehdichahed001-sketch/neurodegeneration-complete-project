"""Acceptance checks comparing exported results to the completed run."""
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from scipy.stats import t

from analysis import DATA, DIR, HPA, HPA_ID, LOG, OUT, TS2_ID, load, read, sha


def test_complete_release_matches_raw_and_independent_bh():
    effects = read(OUT / "effects.tsv")
    summary = read(OUT / "families.tsv")
    assert len(effects) == 2340 and len(summary) == 24
    assert not effects.duplicated(["family", "VARIABLE"]).any()
    assert set(effects.status) == {"tested"} and effects.n_genes.eq(14746).all()
    for family, frame in effects.groupby("family"):
        source = DATA / "magma" / "families" / family
        raw = read(f"{source}.gsa.out", sep=r"\s+", comment="#").set_index("VARIABLE").loc[frame.VARIABLE]
        np.testing.assert_array_equal(frame[["beta", "beta_std", "se", "p"]], raw[["BETA", "BETA_STD", "SE", "P"]])
        q = multipletests(raw.P, method="fdr_bh")[1]
        np.testing.assert_allclose(frame.q, q, rtol=1e-13, atol=0)
        np.testing.assert_array_equal(frame.fdr_positive, (q < .05) & (raw.BETA > 0))
        qc = load(LOG / "families" / f"{family}.qc.json")
        assert qc["passed"] and not qc["held_gates"]
        for path, digest in qc["gate_sha256"].items():
            assert load(path)["passed"] and sha(path) == digest
            assert Path(path).stat().st_mtime < Path(f"{source}.console.log").stat().st_mtime
        assert sha(f"{source}.gsa.out") == qc["magma_output_sha256"]
        axis = read(DIR / "common_genes.tsv", dtype={"entrez": str}).entrez
        assert read(f"{source}.covar.tsv", usecols=["GENE"], dtype=str).GENE.equals(axis)
        assert len(frame) == (48 if frame.atlas.iloc[0] == HPA_ID else 147)


def test_controls_match_independent_bh_and_direct_ols_targets():
    for atlas in [HPA_ID, TS2_ID]:
        frame = read(OUT / "controls" / f"{atlas}.tsv")
        prop = pd.read_parquet(DATA / f"{atlas}.primary.parquet").set_index("GENE")
        for control, rows in frame.groupby("control"):
            np.testing.assert_allclose(rows.q, multipletests(rows.p, method="fdr_bh")[1], rtol=1e-13)
            if atlas == HPA_ID:
                score = read(HPA / "Scz_new.genes.out", sep=r"\s+", dtype={"GENE": str}).set_index("GENE").ZSTAT
            else:
                score = read(f"data/magma/{control}.z.tsv", dtype={"entrez": str}).set_index("entrez").z
            keys = prop.index.intersection(score.index)
            for row in rows.loc[rows.prespecified_target].itertuples():
                matrix = sm.add_constant(prop.loc[keys, ["mean_expr", row.VARIABLE]])
                ref = sm.OLS(score.loc[keys], matrix).fit()
                beta, se, statistic = (est.loc[row.VARIABLE] for est in (ref.params, ref.bse, ref.tvalues))
                np.testing.assert_allclose([row.beta, row.se, row.t, row.p],
                                           [beta, se, statistic, t.sf(statistic, ref.df_resid)], rtol=1e-11, atol=1e-13)
                assert row.target_passed and len(keys) == row.n_genes


def test_both_atlases_have_identical_gene_axes_and_reported_artifacts_match():
    axis = read(DIR / "common_genes.tsv", dtype={"entrez": str}).entrez
    for atlas in [HPA_ID, TS2_ID]:
        p, r = (pd.read_parquet(DATA / f"{atlas}.{kind}.parquet") for kind in ["primary", "rank_sensitivity"])
        assert p.GENE.equals(axis) and r.GENE.equals(axis)
        np.testing.assert_array_equal(p.mean_expr, r.mean_expr)
        for table in (p, r):
            np.testing.assert_allclose(table.filter(regex=r"^ct_").sum(axis=1), 0, atol=1e-10)
    for line in (OUT / "checksums.sha256").read_text().splitlines():
        digest, path = line.split(maxsplit=1)
        assert sha(path) == digest


def test_expression_properties_against_source_for_five_genes_in_every_label():
    from scipy.stats import rankdata
    import yaml
    import zarr

    from inspect_inputs import EXPRESSION, read_hpa

    common = read(DIR / "common_genes.tsv", dtype={"entrez": str}).iloc[[0, 101, 2700, 8500, 14745]]
    raw, _ = read_hpa(EXPRESSION)
    hpa = raw.loc[raw.Gene.isin(common.hpa_ensembl_id)].pivot(index="Gene", columns="Cell type", values="nCPM")
    cube = Path("data/stats/cube.zarr")
    groups = pd.read_parquet(cube / "groups.parquet")
    genes = pd.Index(pd.read_parquet(cube / "genes.parquet").ensembl_id)
    assays = yaml.safe_load(Path("config/analysis.yaml").read_text())["atlas"]["droplet_assays"]
    cols = genes.get_indexer(common.ensembl_id)
    sums = zarr.open_group(cube, mode="r")["S1"].oindex[:, cols]
    for atlas in [HPA_ID, TS2_ID]:
        labels = read(DATA / f"{atlas}.labels.tsv")
        if atlas == HPA_ID:
            e = np.log2(1 + hpa.loc[common.hpa_ensembl_id, labels.cell_type].to_numpy())
        else:
            e = np.empty((len(common), len(labels)))
            for pos, label in enumerate(labels.cell_type):
                mask = (groups.cell_type.eq(label) & groups.assay.isin(assays)).to_numpy()
                e[:, pos] = sums[mask].sum(axis=0) / groups.n[mask].sum()
        mean = e.mean(axis=1)
        centered = e - mean[:, None]
        ranks = np.array([(rankdata(row) - (len(row)+1)/2)/(len(row)-1) for row in e])
        for model, expected in [("primary", centered), ("rank_sensitivity", ranks)]:
            observed = pd.read_parquet(DATA / f"{atlas}.{model}.parquet").set_index("GENE").loc[common.entrez]
            np.testing.assert_allclose(observed[labels.VARIABLE], expected, atol=1e-13)
            np.testing.assert_allclose(observed.mean_expr, mean, atol=1e-13)

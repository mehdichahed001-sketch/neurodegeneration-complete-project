"""Check the frozen testing families against completed extension outputs."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

ROOT = Path("results/gwas-extension")
DATA = Path("data/gwas-extension")
MANIFEST = Path(__file__).with_name("admission_manifest.json")
TRAITS = json.loads(MANIFEST.read_text())["eligible_endpoints"]


def read(path):
    return pd.read_csv(path, sep="\t")


def check_bh(p, q):
    observed = p.notna()
    expected = false_discovery_control(p.fillna(1))
    np.testing.assert_allclose(q[observed], expected[observed], rtol=1e-12, atol=1e-15)
    assert q[~observed].isna().all()


def test_frozen_testing_families():
    primary = read(ROOT / "primary.tsv")
    table = read(ROOT / "associations.tsv.gz")
    assert not table.duplicated(["trait", "spec_variant", "analysis", "cell_type"]).any()
    assert primary.groupby("trait").size().to_dict() == dict.fromkeys(TRAITS, 147)
    assert set(table.trait) == set(TRAITS)
    variants = read(Path("results/qc/gene_attrition.tsv")).set_index("variant").groups_retained
    variant_counts = variants.loc[variants.index.str.startswith("lodo_") | variants.index.isin(
        ["primary", "paper_defaults", "fine", "no_testis", "chem_3p_only"])]
    masks = {"lbd": {"no_APOE"}, "ftd": {"no_APOE", "no_MAPT_region"}, "hd": {"no_HTT_region"}}
    for trait in TRAITS:
        endpoint = table.loc[table.trait.eq(trait)]
        counts = endpoint.loc[endpoint.analysis.eq("primary")].groupby("spec_variant").size()
        assert counts.to_dict() == variant_counts.to_dict()
        secondary = endpoint.loc[endpoint.analysis.ne("primary")]
        analyses = {"no_MHC", "spearman", "covariate_adj", "circshift_diag"} | masks[trait]
        assert secondary.groupby(["spec_variant", "analysis"]).size().to_dict() == {
            ("primary", analysis): 147 for analysis in analyses
        }
    check_bh(primary.p, primary.fdr_across_admitted_primary)
    for _, group in table.loc[table.label.ne("diagnostic")].groupby(["trait", "spec_variant", "analysis"]):
        check_bh(group.p, group.fdr)
    diagnostic = table.loc[table.label.eq("diagnostic")]
    assert diagnostic.groupby("trait").size().to_dict() == dict.fromkeys(TRAITS, 147)
    assert diagnostic.analysis.eq("circshift_diag").all()
    assert diagnostic.fdr.isna().all()
    steps = diagnostic.p.dropna() * 1001
    assert steps.between(1 - 1e-12, 1001 + 1e-12).all()
    np.testing.assert_allclose(steps, np.round(steps), rtol=0, atol=1e-10)
    for trait in TRAITS:
        gp = read(ROOT / f"{trait}.gp.tsv")
        labels = primary.loc[primary.trait.eq(trait), "cell_type"]
        assert len(gp) == 147 and set(gp.cell_type) == set(labels)
        check_bh(gp.P, gp.fdr)


def test_robustness_and_influence_reporting():
    primary = read(ROOT / "primary.tsv")
    table = read(ROOT / "associations.tsv.gz")
    stability = read(ROOT / "lodo_stability.tsv").set_index(["trait", "cell_type"])
    lodo = table.loc[table.spec_variant.str.startswith("lodo_")]
    assert lodo.groupby("trait").spec_variant.nunique().to_dict() == dict.fromkeys(TRAITS, 24)
    assert set(stability.index) == set(primary.loc[primary.fdr.lt(.05), ["trait", "cell_type"]].itertuples(index=False, name=None))
    for (trait, cell_type), row in stability.iterrows():
        tests = lodo.loc[lodo.trait.eq(trait) & lodo.cell_type.eq(cell_type)]
        assert row.estimable == tests.p.notna().sum()
        assert row.retained_fdr == tests.fdr.lt(.05).sum()
        assert row.planned_donors == 24
        assert row.fraction_of_24 == row.retained_fdr / 24
    for trait in TRAITS:
        family = primary.loc[primary.trait.eq(trait)].sort_values("p")
        hits = family.loc[family.fdr.lt(.05)]
        selected = hits if len(hits) else family.head(3)
        influence = read(DATA / trait / "influence.primary.tsv")
        assert set(influence.cell_type) == set(selected.cell_type)
        assert influence.descriptive_fallback.eq(hits.empty).all()
        for row in selected.itertuples():
            genes = influence.loc[influence.cell_type.eq(row.cell_type) & influence.is_influential, "gene"]
            assert row.n_influential == len(genes)
            if len(genes):
                assert row.top_influential == "|".join(genes.head(5).astype(str))
            else:
                assert pd.isna(row.top_influential)

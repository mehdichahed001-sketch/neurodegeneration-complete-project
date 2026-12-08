"""Independently reconcile synthesis inputs and recompute archived BH adjustments."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd

O = Path("results/integrated-synthesis")
X = Path("results/gwas-extension")
C = Path("results/central-peripheral")
A = Path("results/central-peripheral-audit")
E = Path("results/scientific-enhancement")
EA = Path("results/scientific-enhancement-audit")
M = Path("results/ad-molecular-gates")
claims = []


def table(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def obj(path):
    return json.loads(Path(path).read_text())


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=5.1e-16, equal_nan=True)


def record(key, actual, expected, source, check="independent reconciliation"):
    if isinstance(actual, (int, float)) and not isinstance(actual, bool):
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=0)
    else:
        assert actual == expected, (key, actual, expected)
    claims.append((key, json.dumps(actual, allow_nan=False), str(source), check))


def numeric_row(key, reported, original, columns, source):
    for target, source_column in columns.items():
        actual, expected = reported[target], original[source_column]
        if actual is None or pd.isna(expected):
            assert actual is None and pd.isna(expected), (key, target)
        elif isinstance(actual, str):
            record(f"{key}.{target}", actual, str(expected), source)
        else:
            record(f"{key}.{target}", actual, float(expected), source)


def bh(p, slots=None):
    values = np.asarray(p, dtype=float)
    assert (np.isfinite(values) & (values >= 0) & (values <= 1)).all()
    order = np.argsort(values, kind="stable")
    total = len(values) if slots is None else slots
    scaled = values[order] * total / np.arange(1, len(values) + 1)
    adjusted = np.empty_like(values)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
    return adjusted


def mask(frame, field):
    return frame[field].lt(.05)


def identities(frame, q):
    return set(frame.loc[mask(frame, q), "cell_type"])


def sha(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    facts = obj(O / "facts.json")
    raw_sources = {
        "anchor": Path("results/associations.tsv.gz"),
        "extension": X / "associations.tsv.gz",
    }
    frozen = pd.concat([table(p) for p in raw_sources.values()], ignore_index=True)
    for kind, source in raw_sources.items():
        record(f"n_{kind}_rows", facts[f"n_{kind}_rows"], len(table(source)), source)
    anchor_traits = set(frozen.iloc[:facts["n_anchor_rows"]].trait)
    primary = frozen.query("spec_variant == 'primary' and analysis == 'primary'")
    pooled = table(X / "primary.tsv")
    close(pooled.fdr_across_admitted_primary, bh(pooled.p))
    atlas = table(A / "evidence_atlas.tsv")
    aggregate = table(C / "effects.tsv")
    family_counts = table(C / "families.tsv").set_index("family")
    for key, actual, source in [
        ("n_evidence_atlas", len(atlas), A / "evidence_atlas.tsv"),
        ("n_ts2_historical", sum(atlas.atlas == "ts2_body_ocular"), A / "evidence_atlas.tsv"),
        ("n_hpa_only", sum(atlas.atlas == "hpa_brain"), A / "evidence_atlas.tsv"),
        ("n_aggregate_rows", len(aggregate), C / "effects.tsv"),
        ("n_aggregate_families", aggregate.family.nunique(), C / "effects.tsv"),
    ]:
        record(key, facts[key], int(actual), source)
    reported_census = table(O / "family_census.tsv").set_index("family")
    assert reported_census.index.is_unique
    census_checked = set()

    def census(family, size, q):
        line = reported_census.loc[family]
        assert line.tests == size and line.reported_fdr == q.count(), family
        if q.count():
            assert line.q_below_0_05 == q.lt(.05).sum(), family
        else:
            assert pd.isna(line.q_below_0_05), family
        census_checked.add(family)

    for key, data in frozen.groupby(["trait", "spec_variant", "analysis"]):
        tested = data.dropna(subset=["fdr"])
        close(tested.fdr, bh(tested.p))
        census(".".join(key), len(data), data.fdr)
    census("extension_pooled_primary", len(pooled), pooled.fdr_across_admitted_primary)

    for name, data in aggregate.groupby("family"):
        saved = table(C / "families" / f"{name}.tsv")
        pd.testing.assert_frame_equal(data[saved.columns].reset_index(drop=True), saved, check_dtype=False)
        magma_path = Path("data/central-peripheral/magma/families") / f"{name}.gsa.out"
        magma = pd.read_csv(magma_path, sep=r"\s+", comment="#").set_index("VARIABLE")
        model = data.query("status == 'tested'").set_index("VARIABLE")
        for printed, column in {"NGENES":"n_genes", "BETA":"beta", "BETA_STD":"beta_std", "SE":"se", "P":"p"}.items():
            close(model[column], magma.loc[model.index, printed])
        close(model.q, bh(model.p, len(data)))
        frame = family_counts.loc[name]
        assert (frame.slots, frame.tested, frame.discoveries) == (len(data), len(model), mask(model, "q").sum())
        census(name, len(data), data.q)
    counts = table(O / "endpoint_discoveries.tsv").set_index("trait")
    gp, donor = {}, {}
    for trait, submitted in facts["basics"].items():
        data = primary.query("trait == @trait")
        source = raw_sources["anchor" if trait in anchor_traits else "extension"]
        top = data.sort_values("p", kind="stable").iloc[0]
        numeric_row(trait + ".lead", submitted, top, {k:k for k in ["beta","se","p","fdr","r2","n_genes","cell_type"]}, source)
        for label, query in {"fine":"spec_variant == 'fine' and analysis == 'primary'", "spearman":"analysis == 'spearman'"}.items():
            record(f"{trait}.{label}", submitted[label], len(identities(frozen.query("trait == @trait").query(query), "fdr")), source)
        stem = X / f"{trait}.gp" if len(trait) <= 3 else Path("results/gp") / trait
        gp[trait] = table(f"{stem}.tsv")
        gp_print = pd.read_csv(f"{stem}.gsa.out", sep=r"\s+", comment="#").set_index("VARIABLE")
        for column in ("BETA", "BETA_STD", "NGENES", "SE", "P"):
            close(gp[trait][column], gp_print.loc[gp[trait].VARIABLE, column])
        close(gp[trait].fdr, bh(gp[trait].P))
        donor[trait] = table(E / "donor" / f"{trait}.tsv")
        d = donor[trait].dropna(subset=["q"])
        close(d.q, bh(d.p, len(donor[trait])))
        census(trait + ".mean_conditioned_MAGMA", len(gp[trait]), gp[trait].fdr)
        census(trait + ".donor_balanced_seismic", len(donor[trait]), donor[trait].q)
        sets = {"primary": (data, "fdr", source), "gene_property": (gp[trait], "fdr", f"{stem}.tsv"),
                "donor_balanced": (donor[trait], "q", E / "donor" / f"{trait}.tsv")}
        for key, atlas_name in (("hpa","hpa_brain"), ("ts2","ts2_body_ocular")):
            for label, transform in (("centered", "primary"), ("rank", "rank_sensitivity")):
                sets[f"{key}_{label}"] = (aggregate.query("endpoint == @trait and atlas == @atlas_name and predictor == @transform"), "q", C / "effects.tsv")
        for label, (frame, q, origin) in sets.items():
            record(f"{trait}.discoveries.{label}", submitted["counts"][label], len(identities(frame, q)), origin, "count of q < 0.05")
            record(f"{trait}.slots.{label}", submitted["slots"][label], len(frame), origin)
            assert counts.loc[trait, label] == submitted["counts"][label]
    co = table("config/inputs.tsv").set_index("key")
    adm_path = Path("exploratory/gwas-extension/admission_manifest.json")
    adm = obj(adm_path)
    for row in facts["cohorts"]:
        key = row["trait"]
        if key in raw_trait_names():
            numeric_row("cohort." + key, row, co.loc[key], {"accession":"accession","cases":"n_cases","controls":"n_controls","proxy":"n_proxy"}, "config/inputs.tsv")
        else:
            numeric_row("cohort." + key, row, adm["endpoints"][key], {"accession":"accession","nominal":"nominal_n"}, adm_path)
    for col in ("accession", "endpoint", "cases", "controls", "proxy", "nominal"):
        assert table(O / "phenotype_sources.tsv").fillna("").set_index("trait")[col].to_dict() == pd.DataFrame(facts["cohorts"]).fillna("").set_index("trait")[col].to_dict()
    axes_path = Path("exploratory/central-peripheral/common_genes.tsv")
    axes = table(axes_path)
    record("common_genes", facts["common_genes"], len(axes), axes_path)
    record("common_hpa_zero", facts["common_hpa_zero"], int(axes.hpa_all_48_zero.sum()), axes_path)
    record("hpa_labels", facts["hpa_labels"], aggregate.query("atlas == 'hpa_brain'").cell_type.nunique(), C / "effects.tsv")
    ts2 = primary.query("trait == 'AD_bellenguez2022'")
    intake = Path("exploratory/central-peripheral/intake.qc.json")
    record("ts2.labels", facts["ts2"]["labels"], ts2.cell_type.nunique(), raw_sources["anchor"])
    record("ts2.cells", facts["ts2"]["cells"], int(ts2.n_cells.sum()), raw_sources["anchor"])
    record("ts2.donors", facts["ts2"]["donors"], obj(intake)["ts2_primary"]["donors"], intake)
    g1_path = Path("results/qc/g1_passed.json")
    g1 = obj(g1_path)
    record("g1_labels", facts["g1_labels"], len(g1["spearman"]), g1_path)
    record("g1_delta", facts["g1_delta"], g1["max_abs_delta"], g1_path, "exact source field")
    control_path = Path("results/qc/control_associations.tsv")
    controls = table(control_path)
    for trait, rows in controls.groupby("trait"):
        close(rows.FDR, bh(rows.pvalue))
    for result in facts["g2"]:
        original = controls[(controls.trait == result["trait"]) & (controls.cell_type == result["cell_type"])].iloc[0]
        numeric_row(result["trait"], result, original, {"FDR":"FDR"}, control_path)
    ad = facts["ad"]
    ad_code = "AD_bellenguez2022"
    ad_orig = identities(ts2, "fdr")
    lodo = frozen.query("trait == @ad_code and analysis == 'primary' and spec_variant.str.startswith('lodo')", engine="python")
    retain = lodo.groupby("cell_type").fdr.apply(lambda q: sum(q < .05))
    for key, count, provenance in [
        ("primary_and_gp", len(ad_orig & identities(gp[ad_code], "fdr")), f"{raw_sources['anchor']}; results/gp/{ad_code}.tsv"),
        ("primary_and_donor", len(ad_orig & identities(donor[ad_code], "q")), f"{raw_sources['anchor']}; {E}/donor/{ad_code}.tsv"),
        ("primary_apoe_retained", len(ad_orig & identities(frozen.query("trait == @ad_code and analysis == 'no_APOE'"), "fdr")), raw_sources["anchor"]),
        ("perfect_scheduled_lodo", int((retain.loc[list(ad_orig)] == lodo.spec_variant.nunique()).sum()), raw_sources["anchor"]),
        ("scheduled_lodo_slots", lodo.spec_variant.nunique(), raw_sources["anchor"]),
    ]:
        record("ad." + key, ad[key], count, provenance)
    for panel, code in [("hpa", "hpa_brain"), ("ts2", "ts2_body_ocular")]:
        models = aggregate.query("endpoint == @ad_code and atlas == @code")
        centered, rank = (identities(x, "q") for _, x in models.groupby("predictor"))
        record(f"ad.ad_{panel}_both", ad[f"ad_{panel}_both"], len(centered & rank), C / "effects.tsv")
    for row in facts["plot_data"]["selected_ad"]:
        found = aggregate[(aggregate.endpoint == ad_code) & (aggregate.atlas == row["atlas"]) &
                          (aggregate.cell_type == row["cell_type"]) & (aggregate.predictor == row["predictor"])].iloc[0]
        numeric_row("plot.AD." + ".".join(row[k] for k in ("atlas","cell_type","predictor")), row, found, {key: key for key in ("beta", "se", "beta_std", "q")}, C / "effects.tsv")
    hd = facts["hd"]
    hd_models = frozen.query("trait == 'hd' and cell_type == 'type i pneumocyte'")
    omissions = hd_models.loc[hd_models.spec_variant.str.startswith("lodo")]
    record("hd.lodo.retained_fdr", hd["lodo"]["retained_fdr"], int(mask(omissions, "fdr").sum()), raw_sources["extension"])
    record("hd.lodo.planned_donors", hd["lodo"]["planned_donors"], len(omissions), raw_sources["extension"])
    record("hd.non_noop", hd["non_noop"], int(mask(omissions.query("spec_variant != 'lodo_TSP13'"), "fdr").sum()), raw_sources["extension"])
    for row in facts["plot_data"]["hd"]:
        model = hd_models.query("spec_variant == 'primary' and analysis == @row['analysis']").iloc[0]
        numeric_row("hd.mask." + row["analysis"], row, model, {k:k for k in row if k != "analysis"}, raw_sources["extension"])
    for column, dataset, q, source in [
        ("gp_q", gp["hd"], "fdr", X / "hd.gp.tsv"),
        ("donor_q", donor["hd"], "q", E / "donor/hd.tsv"),
        ("extension_pooled_primary_q", pooled.query("trait == 'hd'"), "fdr_across_admitted_primary", X / "primary.tsv"),
        ("aggregate_primary_q", aggregate.query("endpoint == 'hd' and atlas == 'ts2_body_ocular' and predictor == 'primary'"), "q", C / "effects.tsv"),
        ("aggregate_rank_q", aggregate.query("endpoint == 'hd' and atlas == 'ts2_body_ocular' and predictor == 'rank_sensitivity'"), "q", C / "effects.tsv"),
    ]:
        numeric_row("hd", hd["row"], dataset.query("cell_type == 'type i pneumocyte'").iloc[0], {column:q}, source)
    pd_effects = aggregate.query("endpoint == 'PD_nalls2019' and atlas == 'ts2_body_ocular'")
    pd_center, pd_rank = (part.set_index("cell_type") for _, part in pd_effects.groupby("predictor"))
    pd_selected = pd_center.query("q < 0.05")
    for row in facts["plot_data"]["pd_ts2_primary_hits"]:
        label = row["cell_type"]
        assert label in pd_selected.index
        for tag, part in (("primary", pd_center), ("rank", pd_rank)):
            numeric_row("plot.PD." + label, row, part.loc[label], {f"{tag}_beta_std":"beta_std",f"{tag}_q":"q"}, C / "effects.tsv")
    assert {r["cell_type"] for r in facts["plot_data"]["pd_ts2_primary_hits"]} == set(pd_selected.index)
    record("pd.ts2_discoveries_retaining_positive", facts["pd"]["ts2_discoveries_retaining_positive"], int((pd_rank.loc[pd_selected.index].beta > 0).sum()), C / "effects.tsv")
    cnd_path = E / "conditional_magma.tsv"
    cnd = table(cnd_path)
    close(cnd.q, bh(cnd.p, len(cnd)))
    census("conditional_MAGMA_global", len(cnd), cnd.q)
    assert set(reported_census.index) == census_checked
    cnd_submit = facts["conditional"]
    record("conditional.slots", cnd_submit["slots"], len(cnd), cnd_path)
    record("conditional.q_lt", cnd_submit["q_lt"], int(mask(cnd, "q").sum()), cnd_path)
    record("conditional.max_vif", cnd_submit["max_vif"], cnd[["target_vif","comparator_vif","mean_expr_vif"]].to_numpy().max(), cnd_path)
    for row in cnd_submit["positive"]:
        target, comp = row["target"], row["comparator"]
        forward = cnd.query("trait == @ad_code and target == @target and comparator == @comp").iloc[0]
        reverse = cnd.query("trait == @ad_code and target == @comp and comparator == @target").iloc[0]
        numeric_row("conditional." + target, row, forward, {k:k for k in ("beta","se","q")}, cnd_path)
        record("conditional." + target + ".reciprocal_q", row["reciprocal_q"], reverse.q, cnd_path)
    for key in ("primary_ad_driver", "hd_ht_tss"):
        row = facts["ld"][key]
        data = pd.read_parquet(E / "ld" / (row["trait"] + ".parquet"))
        line = data.loc[(data.block == row["block"]) & (data.cell_type == row["cell_type"])].iloc[0]
        record("ld." + key + ".standardized_change", row["standardized_change"], (line.beta_full-line.beta_deleted)/line.se_full, EA / "ld_drivers.tsv")
        numeric_row("ld." + key, row, line, {k:k for k in ("genes_removed","chr","start","stop")}, EA / "ld_drivers.tsv")
    hd_drivers_path = EA / "ld_driver_genes.tsv"
    hd_gene = table(hd_drivers_path).query("trait == 'hd' and cell_type == 'type i pneumocyte' and block_absolute_rank == 1")
    hd_gene = hd_gene.loc[hd_gene.published_primary_dfbetas.idxmax()]
    numeric_row("hd.leading_block_gene", hd["leading_block_gene"], hd_gene,
                {key:key for key in ("symbol","published_primary_dfbetas")}, hd_drivers_path)
    mol = facts["molecular"]
    candidates_path = Path("results/ad-myeloid-plasma/candidates.tsv")
    candidates = table(candidates_path)
    decisions = table(M / "decisions.tsv")
    record("molecular.candidate_counts.frozen_gene_list", mol["candidate_counts"]["frozen_gene_list"], len(table("results/ad-myeloid-plasma/selection_decisions.tsv")), "results/ad-myeloid-plasma/selection_decisions.tsv")
    record("molecular.candidate_counts.selected", mol["candidate_counts"]["selected"], int(candidates.selected.sum()), candidates_path)
    held = candidates.loc[candidates.selected & (candidates.cis_window_touches_APOE | candidates.cis_window_touches_MHC)]
    record("molecular.candidate_counts.complex_region_hold", mol["candidate_counts"]["complex_region_hold"], len(held), candidates_path)
    record("molecular.candidate_counts.primary_eligible", mol["candidate_counts"]["primary_eligible"], int(candidates.selected.sum()) - len(held), candidates_path)
    assert set(held.entrez) == set(decisions.query("decision == 'not_queried_frozen_hold'").entrez)
    assert decisions.query("decision != 'not_queried_frozen_hold'").groupby("entrez").source.nunique().nunique() == 1
    for key in ("held","unavailable"):
        record("molecular." + key, mol[key], int((decisions.decision == key).sum()), M / "decisions.tsv")
    record("molecular.prod", mol["prod"], int(decisions.production_models.sum()), M / "decisions.tsv")
    ancestry = table(M / "ancestry.tsv").query("source == 'alasoo'").iloc[0]
    record("molecular.alasoo_eur", mol["alasoo_eur"], int(ancestry.EUR), M / "ancestry.tsv")
    qc = obj(M / "gate_audit.qc.json")
    record("molecular.matched_adam10", mol["matched_adam10"], qc["matched_snps"], M / "gate_audit.qc.json", "exact source field")
    record("molecular.ad_nominal_median", mol["ad_nominal_median"], qc["ad_n_median"], M / "gate_audit.qc.json", "exact source field")
    record("molecular.n_outlier.n_ad", mol["n_outlier"]["n_ad"], qc["unconditioned_axis_n_outlier_variants"][0]["n_ad"], M / "gate_audit.qc.json", "exact source field")
    record("molecular.alasoo_n", mol["alasoo_n"], qc["alasoo_n_max"], M / "gate_audit.qc.json", "exact source field")
    record("molecular.adam10_lead", mol["adam10_lead"], qc["published_AD_sentinel"]["rsid"], M / "gate_audit.qc.json", "exact source field")
    assays_path = Path("results/ad-molecular-preflight/assays.tsv")
    assay = table(assays_path)
    for source, count in mol["assay_counts"].items():
        record(f"molecular.assays.{source}", count, int(((assay.source == source) & (assay.assay_role == "primary")).sum()), assays_path)
    ledgers = sorted(Path("results").glob("*/checksums.sha256"))
    assert len(ledgers) == 7
    checks = 0
    for ledger in ledgers:
        for line in ledger.read_text().splitlines():
            digest, path = line.split(maxsplit=1)
            assert sha(path) == digest, (ledger, path)
            checks += 1
    pd.DataFrame(claims, columns=["claim_key","verified_value","frozen_source","verification"]).to_csv(O / "numerical_claims.tsv", sep="\t", index=False)
    (O / "verification.json").write_text(json.dumps({
        "status":"pass", "numerical_values_checked":len(claims), "fdr_families_checked":len(census_checked),
        "aggregate_MAGMA_outputs_compared":aggregate.family.nunique(), "frozen_ledgers":len(ledgers),
        "frozen_checksum_entries_checked":checks,
    }, indent=2) + "\n")


def raw_trait_names():
    return {"AD_bellenguez2022", "PD_nalls2019", "ALS_vanrheenen2021_EUR"}


if __name__ == "__main__":
    main()

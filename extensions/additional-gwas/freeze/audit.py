"""Audit frozen association tables, gene diagnostics and provenance without writing to them."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student_t
import yaml

ANCHOR = "cb15d2527d705e017b6b3f41e3bd5deebd59430f"
EXTENSION = "6e27488c15a74024b6d7d86e36ea38dd3fc7251d"
EXT = Path("exploratory/gwas-extension")
RESULTS = Path("results/gwas-extension")
DATA = Path("data/gwas-extension")
PRIMARY = "primary"
ALPHA = .05
TRAITS = {
    "AD_bellenguez2022": ("AD", "Anchor", "Susceptibility"),
    "PD_nalls2019": ("PD", "Anchor", "Susceptibility"),
    "ALS_vanrheenen2021_EUR": ("ALS", "Anchor", "Susceptibility"),
    "lbd": ("LBD", "Extension", "Susceptibility"),
    "ftd": ("FTD", "Extension", "Sporadic susceptibility"),
    "hd": ("HD", "Extension", "Clinical modifier"),
}


def read(base, path, **options):
    path = base / path
    if not path.is_file():
        path = path.with_name(path.name + ".gz")
    return pd.read_csv(path, sep=options.pop("sep", "\t"), **options)


def read_json(base, path):
    return json.loads((base / path).read_text())


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def bh(values):
    """Step-up BH with fixed slots for missing estimates."""
    p = values.fillna(1).to_numpy()
    order = np.argsort(p)
    ranks = np.arange(1, len(p) + 1)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum.accumulate((p[order] * len(p) / ranks)[::-1])[::-1].clip(0, 1)
    adjusted[values.isna()] = np.nan
    return adjusted


def same(observed, expected, atol=2e-13):
    np.testing.assert_allclose(observed, expected, rtol=2e-11, atol=atol)


def ols(x, y):
    """Audit with centered cross-products and residuals computed from the fitted slopes."""
    xc = x - x.mean(axis=0)
    yc = y - y.mean()
    sxx = np.square(xc).sum(axis=0)
    slope = (xc.T @ yc) / sxx
    res = yc[:, None] - xc * slope
    sse = np.square(res).sum(axis=0)
    n = len(y)
    se = np.sqrt(sse / (n - 2) / sxx)
    p = student_t.sf(slope / se, n - 2)
    r2 = 1 - sse / np.square(yc).sum()
    leverage = 1 / n + np.square(xc) / sxx
    deleted_sd = np.sqrt((sse - np.square(res) / (1 - leverage)) / (n - 3))
    influence = (xc * res) / ((1 - leverage) * deleted_sd * np.sqrt(sxx))
    return slope, se, p, r2, influence


def verify(base, output):
    manifest_file = EXT / "admission_manifest.json"
    manifest = read_json(base, manifest_file)
    assert manifest["anchor_commit"] == ANCHOR
    verified = read_json(base, DATA / "verified_admission.json")
    assert verified["passed"] and verified["manifest_sha256"] == sha256(base / manifest_file)
    assert verified["endpoints"] == manifest["eligible_endpoints"]
    for file, digest in manifest["anchored_evidence_sha256"].items():
        assert sha256(base / file) == digest, file
    for field, file in (("extension_protocol_sha256", EXT / "PROTOCOL.md"),
                        ("ftd_amendment_sha256", EXT / "FTD_AMENDMENT.md")):
        assert sha256(base / file) == manifest[field]
    checksum_file = base / RESULTS / "checksums.sha256"
    files = [line.split(maxsplit=1) for line in checksum_file.read_text().splitlines()]
    for digest, file in files:
        assert sha256(base / file) == digest, file

    initial = read(base, "results/associations.tsv.gz")
    extension = read(base, RESULTS / "associations.tsv.gz", dtype={"tissue": "string"})
    primary_ext = read(base, RESULTS / "primary.tsv", dtype={"tissue": "string"})
    provenance = read_json(base, DATA / "provenance.json")
    assert provenance["config_sha256"] == sha256(base / "config/analysis.yaml")
    assert provenance["inputs_digest"] == sha256(base / manifest_file)
    assert set(extension.trait) == set(manifest["eligible_endpoints"])
    for field in ("config_sha256", "inputs_digest", "git_commit"):
        assert extension[field].eq(provenance[field]).all()
    for release in (initial, extension):
        assert release.utc.isna().eq(release.analysis.eq("spearman")).all()
    assert extension.loc[extension.utc.notna(), "utc"].eq(provenance["utc"]).all()
    assert initial.config_sha256.eq(provenance["config_sha256"]).all()
    assert initial.inputs_digest.eq(sha256(base / "config/inputs.tsv")).all()
    pd.testing.assert_frame_equal(
        primary_ext[extension.columns].sort_values(["trait", "cell_type"]).reset_index(drop=True),
        extension.loc[extension.label.eq(PRIMARY)].sort_values(["trait", "cell_type"]).reset_index(drop=True),
    )
    same(primary_ext.fdr_across_admitted_primary, bh(primary_ext.p), atol=0)

    variants = read(base, "results/qc/gene_attrition.tsv").set_index("variant").groups_retained
    groups = read(base, "data/spec/primary.groups.tsv")
    primary_labels = set(groups.group)
    assert len(primary_labels) == 147
    cube = pd.read_parquet(base / "data/stats/cube.zarr/groups.parquet")
    retained = cube.loc[cube.cell_type.isin(primary_labels)]
    observed_group_counts = retained.groupby("cell_type").n.sum()
    same(groups.n_cells, observed_group_counts.loc[groups.group])
    cells_per_donor = retained.groupby("donor").n.sum()
    g1 = read_json(base, "results/qc/g1_passed.json")
    normalization = read_json(base, "data/stats/qc/global_target.json")
    assert g1["passed"] and g1["max_abs_delta"] < 1e-8 and min(g1["spearman"].values()) > .9999
    assert normalization["cells"]["eligible"] == cube.n.sum()
    assert read_json(base, "results/qc/g2_controls.json")["passed"]
    controls = read(base, "results/qc/control_associations.tsv")
    for trait, group in controls.groupby("trait"):
        same(group.FDR, bh(group.pvalue), atol=0)
        target = {"T2D_bundled": "type b pancreatic cell", "LDL_zenodo": "hepatocyte"}[trait]
        assert group.loc[group.cell_type.eq(target), "FDR"].lt(ALPHA).all()
    genes = pd.read_parquet(base / "data/raw/metadata/gene_annotations.parquet", columns=["entrez", "symbol"])
    symbols = genes.dropna().drop_duplicates("entrez", keep=False).set_index("entrez").symbol
    alpha = ALPHA
    comparisons, families, influences, admission, hd_masks, hd_mask_genes, hd_lodo = [], [], [], [], [], [], []
    masks = {
        "lbd": {"no_APOE"},
        "ftd": {"no_APOE", "no_MAPT_region"},
        "hd": {"no_HTT_region"},
    }
    for key, (short, release, endpoint) in TRAITS.items():
        ext = release == "Extension"
        table = (extension if ext else initial).loc[lambda frame: frame.trait.eq(key)]
        primary = table.loc[table.label.eq(PRIMARY)].sort_values("p")
        assert len(primary) == 147 and set(primary.cell_type) == primary_labels
        assert not table.duplicated(["spec_variant", "analysis", "cell_type"]).any()
        assert table.p.between(0, 1).all()
        for (variant, analysis), family in table.groupby(["spec_variant", "analysis"]):
            diagnostic = analysis == "circshift_diag"
            label = "diagnostic" if diagnostic else "primary" if (variant, analysis) == (PRIMARY, PRIMARY) else "sensitivity"
            assert family.label.eq(label).all()
            assert len(family) == variants[variant]
            if diagnostic:
                if ext:
                    assert family.fdr.isna().all()
                else:
                    same(family.fdr, bh(family.p), atol=0)
                same(family.p * 1001, np.round(family.p * 1001))
            else:
                same(family.fdr, bh(family.p), atol=0)
            families.append([short, variant, analysis, label, len(family), int(family.p.notna().sum()),
                             "" if diagnostic else int(family.fdr.lt(alpha).sum())])
        assert table.spec_variant.str.startswith("lodo_").groupby(table.spec_variant).first().sum() == 24
        gp_path = RESULTS / f"{key}.gp.tsv" if ext else f"results/gp/{key}.tsv"
        gp = read(base, gp_path).set_index("cell_type")
        assert len(gp) == 147 and set(gp.index) == primary_labels
        same(gp.fdr, bh(gp.P), atol=0)
        raw_path = RESULTS / f"{key}.gp.gsa.out" if ext else f"results/gp/{key}.gsa.out"
        raw = read(base, raw_path, sep=r"\s+", comment="#").set_index("VARIABLE")
        assert raw.index.is_unique and set(raw.index) == set(gp.VARIABLE)
        pd.testing.assert_frame_equal(gp.set_index("VARIABLE")[raw.columns].sort_index(), raw.sort_index())
        model_header = (base / raw_path).read_text()
        assert "# TEST_DIRECTION = one-sided, positive (set), one-sided, positive (covar)" in model_header
        assert "# CONDITIONED_HIDDEN = mean_log_expr (covar)" in model_header
        if ext:
            labels = read(base, DATA / key / "gp_labels.tsv").set_index("VARIABLE")
            assert gp.VARIABLE.map(labels.cell_type).tolist() == gp.index.tolist()
            qc = read_json(base, f"logs/gwas-extension/{key}.gp.qc.json")
            assert qc["status"] == "gene_property_complete" and qc["groups"] == 147
            assert qc["model"] == ["direction-covar=greater", "condition-hide=mean_log_expr"]
        lead = primary.iloc[0]
        hits = primary.loc[primary.fdr.lt(alpha)]
        gp_hits = gp.loc[gp.fdr.lt(alpha)]
        pooled = primary_ext.loc[primary_ext.trait.eq(key)].set_index("cell_type") if ext else None
        comparisons.append([short, release, endpoint, lead.accession, lead.n_genes, lead.cell_type,
                            lead.n_cells, lead.n_donors, lead.beta, lead.se, lead.p, lead.fdr, lead.r2,
                            len(hits), len(gp_hits), gp.fdr.idxmin(), gp.fdr.min(),
                            gp.loc[lead.cell_type, "fdr"], len(set(hits.cell_type) & set(gp_hits.index)),
                            pooled.loc[lead.cell_type, "fdr_across_admitted_primary"] if ext else None])
        families.append([short, PRIMARY, "MAGMA gene property", "complement", len(gp), len(gp), len(gp_hits)])
        if not ext:
            continue
        expected = {v for v in variants.index if v.startswith("lodo_")} | {
            PRIMARY, "paper_defaults", "fine", "no_testis", "chem_3p_only"}
        assert set(table.loc[table.analysis.eq(PRIMARY), "spec_variant"]) == expected
        assert set(table.loc[table.analysis.ne(PRIMARY), "analysis"]) == (
            {"no_MHC", "spearman", "covariate_adj", "circshift_diag"} | masks[key])
        admitted = read_json(base, f"logs/gwas-extension/{key}.admission.qc.json")
        endpoint_manifest = manifest["endpoints"][key]
        assert endpoint_manifest["admission_qc_sha256"] == sha256(base / f"logs/gwas-extension/{key}.admission.qc.json")
        for field, value in admitted.items():
            assert endpoint_manifest[field] == value
        assert admitted["status"] == "input_qc_passed"
        assert primary.accession.eq(endpoint_manifest["accession"]).all()
        score_qc = read_json(base, f"logs/gwas-extension/{key}.magma.qc.json")
        assert score_qc["status"] == "gene_analysis_complete"
        assert score_qc["snps"]["magma_valid_reference"] == admitted["snps"]["primary_input"]
        assert score_qc["total_loss_fraction"] < .20
        gene_gate = read_json(base, DATA / key / "gene_gate.json")
        assert gene_gate["status"] == "passed"
        assert {row["variant"] for row in gene_gate["variants"]} == expected
        assert all(row["passed"] and row["loss_fraction"] <= .10 for row in gene_gate["variants"])
        assert gene_gate["legacy_primary_check"]["passed"]
        gate = next(row for row in gene_gate["variants"] if row["variant"] == PRIMARY)
        eq = read_json(base, DATA / key / "equivalence.json")
        assert eq["passed"] and eq["traits"][0]["flags_equal"] and eq["traits"][0]["max_beta_delta"] < 1e-10
        admission.append([short, admitted["nominal_n"], admitted["eligible_common"], admitted["snps"]["primary_input"],
                          score_qc["total_loss_fraction"], gate["denominator"], gate["scored"], gate["loss_fraction"],
                          len(gene_gate["variants"]), eq["traits"][0]["max_beta_delta"]])
        gene_scores = read(base, DATA / key / "magma.genes.out", sep=r"\s+", dtype={"GENE": str}).set_index("GENE")
        strong = read(base, RESULTS / "bonferroni_genes.tsv", dtype={"GENE": str})
        influence = read(base, DATA / key / "influence.primary.tsv", dtype={"gene": str})
        selected = hits if len(hits) else primary.head(3)
        assert set(influence.cell_type) == set(selected.cell_type)
        for row in selected.itertuples():
            diag = influence.loc[influence.cell_type.eq(row.cell_type)].set_index("gene")
            assert len(diag) == row.n_genes == gate["scored"] and diag.index.is_unique
            assert diag.descriptive_fallback.eq(hits.empty).all()
            matched_scores = gene_scores.loc[diag.index]
            assert matched_scores.N.eq(admitted["nominal_n"]).all()
            same(diag.zstat, matched_scores.ZSTAT)
            b, se, p, r2, dfbetas = ols(diag.specificity.to_numpy()[:, None], diag.zstat.to_numpy())
            same([row.beta, row.se, row.p, row.r2], [b[0], se[0], p[0], r2[0]])
            same(diag.dfbetas, dfbetas[:, 0])
            cutoff = 2 / np.sqrt(len(diag))
            assert diag.is_influential.eq(diag.dfbetas.ge(cutoff)).all()
            flagged = diag.loc[diag.is_influential]
            assert flagged.dfbetas.is_monotonic_decreasing
            assert len(flagged) == row.n_influential and "|".join(flagged.index[:5]) == row.top_influential
            bonf = strong.loc[strong.trait.eq(key)].set_index("GENE")
            assert set(bonf.index) == set(matched_scores.index[matched_scores.P.lt(alpha / row.n_genes)])
            same(bonf.P, matched_scores.loc[bonf.index, "P"])
            for gene, entry in flagged.head(10).iterrows():
                sgr = matched_scores.loc[gene]
                influences.append([short, row.cell_type, hits.empty, gene, symbols.get(gene, gene),
                                   int(sgr.CHR), int(sgr.START), int(sgr.STOP),
                                   entry.specificity, entry.zstat, sgr.P, entry.dfbetas, cutoff, len(flagged)])
        if key == "hd":
            hd_masks, hd_mask_genes = audit_hd(base, table, gene_scores, lead.cell_type, symbols)
            omissions = table.loc[table.cell_type.eq(lead.cell_type) & table.spec_variant.str.startswith("lodo_")]
            for row in omissions.sort_values("spec_variant").itertuples():
                donor = row.spec_variant.removeprefix("lodo_")
                hd_lodo.append([donor, row.n_cells, row.n_donors, row.n_genes, row.beta, row.se, row.p, row.fdr,
                                row.fdr < alpha, row.n_cells < lead.n_cells, donor in cells_per_donor])
                if donor not in cells_per_donor:
                    same([row.beta, row.se, row.p, row.fdr], [lead.beta, lead.se, lead.p, lead.fdr])
            stability = read(base, RESULTS / "lodo_stability.tsv")
            assert len(stability) == 1 and stability.iloc[0].cell_type == lead.cell_type
            stable = stability.iloc[0]
            assert stable.planned_donors == len(omissions) == stable.estimable
            assert stable.retained_fdr == sum(item[8] for item in hd_lodo)
            assert stable.fraction_of_24 == stable.retained_fdr / stable.planned_donors

    families.append(["LBD+FTD+HD", PRIMARY, "Cross-endpoint primary", "secondary", len(primary_ext),
                     primary_ext.p.notna().sum(), primary_ext.fdr_across_admitted_primary.lt(alpha).sum()])
    tables = {
        "six_phenotypes": (comparisons, "phenotype release endpoint accession genes lead_cell_type cells donors beta se p fdr r2 primary_hits gp_hits gp_lead_cell_type gp_min_fdr gp_fdr_at_primary_lead primary_gp_joint_hits extension_pooled_fdr"),
        "fdr_families": (families, "phenotype variant analysis label planned observed discoveries"),
        "top_influence": (influences, "phenotype cell_type descriptive_fallback entrez symbol chr start stop specificity z gene_p dfbetas threshold total_flagged"),
        "admission_and_gates": (admission, "phenotype nominal_n eligible_snps panel_snps snp_loss eligible_genes scored_genes gene_loss variant_gates max_beta_delta"),
        "hd_masks": (hd_masks, "analysis chr start end genes excluded_genes htt_excluded beta se p fdr r2"),
        "hd_mask_genes": (hd_mask_genes, "analysis entrez symbol chr start stop z gene_p"),
        "hd_lodo": (hd_lodo, "omitted_donor cells donors genes beta se p fdr significant contributing_to_group contributing_to_primary_atlas"),
        "atlas_donors": (sorted(cells_per_donor.items()), "donor primary_cells"),
    }
    output.mkdir(parents=True, exist_ok=True)
    for name, (rows, columns) in tables.items():
        table = pd.DataFrame(rows, columns=columns.split())
        if name == "hd_masks":
            table = table.astype({field: "Int64" for field in ("chr", "start", "end")})
        table.to_csv(output / f"{name}.tsv", sep="\t", index=False, na_rep="NA")
    (output / "audit.qc.json").write_text(json.dumps({
        "anchor": ANCHOR, "extension": EXTENSION, "checksum_entries_verified": len(files),
        "prior_association_rows": len(initial), "extension_association_rows": len(extension),
        "missing_spearman_utc": {"anchor": int(initial.utc.isna().sum()), "extension": int(extension.utc.isna().sum())},
        "families_checked": len(families), "output_rows": {name: len(rows) for name, (rows, _) in tables.items()},
        "primary_atlas": {"cells": int(retained.n.sum()), "donors": len(cells_per_donor), "groups": len(groups)},
    }, indent=2) + "\n")


def audit_hd(base, association, score, cell_type, symbols):
    """Rebuild the reported OLS families using the archived columns and gene intervals."""
    matrix = read(base, DATA / "hd/specificity/primary.tsv", dtype={"entrez": str},
                  float_precision="round_trip").set_index("entrez")
    matched = score.loc[matrix.index]
    config = yaml.safe_load((base / "config/analysis.yaml").read_text())
    masks = {PRIMARY: None, "no_HTT_region": {"chr": 4, "start": 2000000, "end": 5000000},
             "no_MHC": config["genes"]["regions_grch37"]["MHC"]}
    results, excluded_genes = [], []
    for analysis, locus in masks.items():
        excluded = pd.Series(False, index=matrix.index)
        if locus:
            excluded = matched.CHR.eq(locus["chr"]) & matched.START.le(locus["end"]) & matched.STOP.ge(locus["start"])
        beta, se, p, r2, _ = ols(matrix.loc[~excluded].to_numpy(), matched.loc[~excluded, "ZSTAT"].to_numpy())
        saved = association.loc[association.spec_variant.eq(PRIMARY) & association.analysis.eq(analysis)]
        saved = saved.set_index("cell_type").loc[matrix.columns]
        for calc, column in ((beta, "beta"), (se, "se"), (p, "p"), (r2, "r2")):
            same(saved[column], calc)
        same(saved.fdr, bh(pd.Series(p)), atol=0)
        assert saved.n_genes.eq((~excluded).sum()).all()
        lead = saved.loc[cell_type]
        bounds = [locus[field] for field in ("chr", "start", "end")] if locus else [None] * 3
        results.append([analysis, *bounds, lead.n_genes, excluded.sum(), bool(excluded.loc["3064"]),
                        lead.beta, lead.se, lead.p, lead.fdr, lead.r2])
        for entry in matched.loc[excluded].sort_values(["CHR", "START"]).itertuples():
            excluded_genes.append([analysis, entry.Index, symbols.get(entry.Index, entry.Index),
                                   entry.CHR, entry.START, entry.STOP, entry.ZSTAT, entry.P])
    return results, excluded_genes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify(args.root, args.output)

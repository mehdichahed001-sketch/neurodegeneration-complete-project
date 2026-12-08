"""Apply the frozen extension sensitivity families after Track A–B equivalence."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from seismic_ts2.io import write_json
from seismic_ts2.ols import circular_shift_p, ols
from seismic_ts2.stats_cube import task_seed

i = snakemake.input
trait = snakemake.wildcards.trait
equivalence = json.loads(Path(i.equivalence).read_text())
if equivalence["passed"] is not True or equivalence["traits"][0]["trait"] != trait:
    raise ValueError("Missing endpoint-specific Track A–B equivalence")
primary = pd.read_csv(i.track_a, sep="\t")
schema = primary.columns
scores = pd.read_csv(i.magma, sep=r"\s+", dtype={"GENE": str}).set_index("GENE")
mean = pd.read_csv(i.mean, sep="\t", dtype={"entrez": str}).set_index("entrez").mean_log_expr
provenance = json.loads(Path(i.provenance).read_text())
tables = []


def input_scores(path):
    return pd.read_csv(path, sep="\t", dtype={"entrez": str},
                       float_precision="round_trip").set_index("entrez")


def fit_family(s, groups, variant, analysis, covariates=None, diagnostic=False):
    z = scores.loc[s.index, "ZSTAT"].to_numpy()
    x = s.to_numpy()
    # A fixed family slot is retained for every unestimable group.
    centered = x - x.mean(axis=0)
    if covariates is not None:
        nuisance = np.column_stack((np.ones(len(z)), covariates))
        q, _ = np.linalg.qr(nuisance)
        centered -= q @ (q.T @ centered)
    valid = np.linalg.norm(centered, axis=0) > 1e-14
    beta, se, t, p, r2 = (np.full(x.shape[1], np.nan) for _ in range(5))
    if valid.any():
        fit = ols(z, x[:, valid], covariates=covariates)
        beta[valid], se[valid], t[valid], p[valid], r2[valid] = fit.beta, fit.se, fit.t, fit.p, fit.r2
        if diagnostic:
            rng = np.random.default_rng(task_seed(snakemake.config["project"]["seed"], f"{trait}:circshift_diag"))
            p[valid] = circular_shift_p(z, x[:, valid], scores.loc[s.index, "CHR"].to_numpy(),
                                       snakemake.config["analyses"]["circshift_diag"]["n_perm"], rng)
    fdr = np.full(len(p), np.nan)
    if not diagnostic:
        fdr[valid] = false_discovery_control(np.where(valid, p, 1.0))[valid]
    counts = groups.set_index("group").loc[s.columns]
    details = pd.DataFrame({
        "trait": trait, "trait_role": "disease", "accession": primary.accession.iloc[0],
        "atlas_release": primary.atlas_release.iloc[0], "spec_variant": variant, "analysis": analysis,
        "label": "diagnostic" if diagnostic else "sensitivity", "granularity": "cell_type",
        "cell_type": s.columns, "tissue": pd.NA, "n_cells": counts.n_cells.to_numpy(),
        "n_donors": counts.n_donors.to_numpy(), "n_genes": len(z), "beta": beta, "se": se,
        "t": t, "p": p, "fdr": fdr, "r2": r2, "n_influential": pd.NA,
        "top_influential": pd.NA, **provenance,
    })
    tables.append(details[schema])


for variant, s, g in zip(snakemake.params.variants, i.specificities, i.groups, strict=True):
    fit_family(input_scores(s), pd.read_csv(g, sep="\t"), variant, "primary")
s = input_scores(i.primary)
meta = pd.read_csv(i.primary_groups, sep="\t")
base = scores.loc[s.index]
cfg = snakemake.config["genes"]["regions_grch37"]
masks = {"no_MHC": cfg["MHC"]}
if trait in ("lbd", "ftd"):
    masks["no_APOE"] = cfg["APOE"]
if trait == "ftd":
    masks["no_MAPT_region"] = {"chr": 17, "start": 43000000, "end": 46000000}
if trait == "hd":
    masks["no_HTT_region"] = {"chr": 4, "start": 2000000, "end": 5000000}
for label, interval in masks.items():
    excluded = base.CHR.eq(interval["chr"]) & base.START.le(interval["end"]) & base.STOP.ge(interval["start"])
    fit_family(s.loc[~excluded], meta, "primary", label)
covariates = np.column_stack((np.log(base.NSNPS), np.log(base.NPARAM / base.NSNPS), mean.loc[s.index]))
fit_family(s, meta, "primary", "covariate_adj", covariates=covariates)
order = base.rename_axis("GENE").reset_index().sort_values(["CHR", "START", "GENE"]).GENE
fit_family(s.loc[order], meta, "primary", "circshift_diag", diagnostic=True)
out = pd.concat(tables, ignore_index=True)
out.to_csv(snakemake.output[0], sep="\t", index=False, na_rep="NA")
write_json(snakemake.log[0], {"tests": len(out), "unestimable": out.loc[out.p.isna(), [
    "spec_variant", "analysis", "cell_type"]].to_dict("records"), "families": len(tables)})

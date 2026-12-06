"""Run the frozen OLS variants and analytic and empirical sensitivity models."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from seismic_ts2.io import write_json
from seismic_ts2.ols import circular_shift_p, ols
from seismic_ts2.stats_cube import task_seed

i = snakemake.input
if json.loads(Path(i.equivalence).read_text()).get("passed") is not True:
    raise ValueError("Production Track A–B equivalence is required")
trait = snakemake.wildcards.trait
config = snakemake.config
prov = json.loads(Path(i.provenance).read_text())
scores = pd.read_csv(i.magma, sep=r"\s+", dtype={"GENE": str}).set_index("GENE")
reference = pd.read_csv(i.primary, sep="\t", dtype={"entrez": str},
                        float_precision="round_trip").set_index("entrez")
primary_groups = pd.read_csv(i.primary_groups, sep="\t").set_index("group")
mean_log_expr = pd.read_csv(i.mean, sep="\t", dtype={"entrez": str}).set_index("entrez")["mean_log_expr"]
schema = pd.read_csv(i.track_a, sep="\t", nrows=0).columns
tables = []


def analyze(s, groups, variant, analysis, covariates=None, diagnostic=None):
    if s.empty or not s.index.is_unique or not s.columns.equals(groups.loc[s.columns].index):
        raise ValueError(f"Invalid specificity input for {variant}/{analysis}")
    z = scores.loc[s.index, "ZSTAT"].to_numpy()
    fit = ols(z, s.to_numpy(), covariates=covariates)
    p = fit.p if diagnostic is None else diagnostic
    groups = groups.loc[s.columns]
    extent = pd.DataFrame({
        "trait": trait, "trait_role": "disease", "accession": config["traits"][trait]["accession"],
        "atlas_release": config["atlas"]["release"], "spec_variant": variant, "analysis": analysis,
        "label": "diagnostic" if diagnostic is not None else "sensitivity", "granularity": "cell_type",
        "cell_type": s.columns, "tissue": pd.NA, "n_cells": groups.n_cells.to_numpy(),
        "n_donors": groups.n_donors.to_numpy(), "n_genes": len(s),
        "beta": fit.beta, "se": fit.se, "t": fit.t, "p": p, "fdr": false_discovery_control(p), "r2": fit.r2,
        "n_influential": pd.NA, "top_influential": pd.NA, **prov,
    })
    tables.append(extent[schema])


for variant, path, sidecar in zip(snakemake.params.variants, i.specificities, i.groups, strict=True):
    s = pd.read_parquet(path)
    if not s.index.isin(reference.index).all():
        raise ValueError(f"{variant} contains genes outside the primary common universe")
    analyze(s, pd.read_csv(sidecar, sep="\t").set_index("group"), variant, "primary")

base = scores.loc[reference.index]
for name in ("no_APOE", "no_MHC"):
    if name == "no_APOE" and not trait.startswith("AD_"):
        continue
    masks = []
    for region in config["analyses"][name]["exclude_regions"]:
        interval = config["genes"]["regions_grch37"][region]
        masks.append(base.CHR.eq(interval["chr"]) & base.START.le(interval["end"]) & base.STOP.ge(interval["start"]))
    exclude = pd.concat(masks, axis=1).any(axis=1)
    analyze(reference.loc[~exclude], primary_groups, "primary", name)

covariates = np.column_stack((np.log(base.NSNPS), np.log(base.NPARAM / base.NSNPS),
                              mean_log_expr.loc[reference.index]))
analyze(reference, primary_groups, "primary", "covariate_adj", covariates=covariates)
ordered = base.reset_index().sort_values(["CHR", "START", "GENE"]).set_index("GENE")
s = reference.loc[ordered.index]
options = config["analyses"]["circshift_diag"]
if not options["within_chromosome"] or not options["diagnostic"]:
    raise ValueError("Circular shifts require chromosome blocks and diagnostic labeling")
rng = np.random.default_rng(task_seed(config["project"]["seed"], f"{trait}:circshift_diag"))
empirical = circular_shift_p(ordered.ZSTAT.to_numpy(), s.to_numpy(), ordered.CHR.to_numpy(), options["n_perm"], rng)
analyze(s, primary_groups, "primary", "circshift_diag", diagnostic=empirical)

table = pd.concat(tables, ignore_index=True)
table.to_csv(snakemake.output[0], sep="\t", index=False, na_rep="NA")
write_json(snakemake.log[0], {"tests": len(table), "permutation_count": options["n_perm"],
                             "frames": table.groupby(["spec_variant", "analysis"])[["n_genes", "n_cells"]]
                             .agg({"n_genes": "first", "n_cells": "sum"}).reset_index().to_dict("records")})

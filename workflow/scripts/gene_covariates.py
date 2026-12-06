"""Compute per-cell mean log expression and assemble MAGMA gene covariates."""

from pathlib import Path

import numpy as np
import pandas as pd
import zarr

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
u = pd.read_csv(i.universe, sep="\t", dtype={"entrez": str})
scores = pd.read_csv(i.specificity, sep="\t", dtype={"entrez": str},
                     float_precision="round_trip").set_index("entrez")
group_counts = pd.read_csv(i.groups, sep="\t")
groups = pd.read_parquet(Path(i.cube, "groups.parquet"))
keep = groups.cell_type.isin(group_counts["group"]) & groups.assay.isin(snakemake.config["atlas"]["droplet_assays"])
gene_axis = pd.Index(pd.read_parquet(Path(i.cube, "genes.parquet"))["ensembl_id"])
rows = np.flatnonzero(keep)
n = int(groups.loc[keep, "n"].sum())
if n != group_counts.n_cells.sum() or not scores.index.equals(pd.Index(u.entrez, name="entrez")):
    raise ValueError("Primary expression covariates disagree with the verified gene or cell axis")
sums = zarr.open_group(i.cube, mode="r")["S1"]
averages = np.concatenate([sums.oindex[rows, start:start + sums.chunks[1]].sum(axis=0) / n
                           for start in range(0, len(gene_axis), sums.chunks[1])])
mean = pd.Series(averages, index=gene_axis).loc[u.ensembl_id].to_numpy()
if not np.isfinite(mean).all():
    raise ValueError("Nonfinite mean expression")
pd.DataFrame({"entrez": u.entrez, "mean_log_expr": mean}).to_csv(o.mean, sep="\t", index=False)
keys = [f"ct_{k:03d}" for k in range(1, scores.shape[1] + 1)]
pd.DataFrame({"VARIABLE": keys, "cell_type": scores.columns}).to_csv(o.labels, sep="\t", index=False)
scores.columns = keys
scores.assign(mean_log_expr=mean).rename_axis("GENE").to_csv(o.covar, sep="\t")
write_json(snakemake.log[0], {"genes": len(u), "cells": n, "groups": len(keys)})

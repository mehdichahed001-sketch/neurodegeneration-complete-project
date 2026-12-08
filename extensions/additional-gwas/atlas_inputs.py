"""Use the anchored atlas mapping and primary cells for extension covariates."""
from pathlib import Path

import numpy as np
import pandas as pd
import zarr

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
audit = pd.read_csv(i.audit, sep="\t").set_index("variant")
mapped = pd.read_parquet(i.mapped).astype({"entrez": str})
annotation = pd.read_parquet(i.annotation)
annotation = annotation[annotation.protein_coding_autosomal & annotation.entrez.notna()].copy()
annotation["entrez"] = annotation.entrez.astype(str)
if annotation.entrez.duplicated().any() or annotation.ensembl_id.duplicated().any():
    raise ValueError("Anchored atlas map is ambiguous")
if mapped.duplicated().any() or not mapped.groupby("variant").size().sort_index().equals(
        audit.uniquely_mapped.sort_index().rename(None)):
    raise ValueError("Anchored ID ledger and verified denominators disagree")
union = annotation[annotation.entrez.isin(mapped.entrez)]
if len(union) != mapped.entrez.nunique():
    raise ValueError("An audited Entrez ID is missing from the annotation")
union[["ensembl_id", "entrez"]].to_csv(o.universe, sep="\t", index=False)
primary = union[union.entrez.isin(mapped.loc[mapped.variant.eq("primary"), "entrez"])]
group_counts = pd.read_csv(i.groups, sep="\t")
groups = pd.read_parquet(Path(i.cube, "groups.parquet"))
keep = groups.cell_type.isin(group_counts.group) & groups.assay.isin(snakemake.config["atlas"]["droplet_assays"])
rows = np.flatnonzero(keep)
n = int(groups.loc[keep, "n"].sum())
if n != group_counts.n_cells.sum() or len(group_counts) != 147:
    raise ValueError("Extension primary cell axis differs from the anchored analysis")
gene_axis = pd.Index(pd.read_parquet(Path(i.cube, "genes.parquet"))["ensembl_id"])
sums = zarr.open_group(i.cube, mode="r")["S1"]
means = np.concatenate([sums.oindex[rows, start:start+sums.chunks[1]].sum(axis=0) / n
                        for start in range(0, len(gene_axis), sums.chunks[1])])
primary.assign(mean_log_expr=pd.Series(means, index=gene_axis).loc[primary.ensembl_id].to_numpy())[
    ["entrez", "mean_log_expr"]].to_csv(o.mean, sep="\t", index=False)
write_json(snakemake.log[0], {"atlas_gene_union": len(union), "primary_genes": len(primary),
                             "primary_groups": len(group_counts), "primary_cells": n})

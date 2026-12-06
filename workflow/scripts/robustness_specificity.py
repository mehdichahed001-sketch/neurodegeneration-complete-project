"""Recompute a sensitivity specificity from the same audited cube."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import zarr

from seismic_ts2.io import write_json
from seismic_ts2.specificity import specificity
from seismic_ts2.stats_cube import STAT_NAMES

i, o = snakemake.input, snakemake.output
name = snakemake.wildcards.robust_variant
settings = snakemake.config["atlas"]
qc = settings["qc"]
expected = pd.read_csv(i.audit, sep="\t").set_index("variant").loc[name]
groups = pd.read_parquet(Path(i.cube, "groups.parquet"))
gene_ids = pd.read_parquet(Path(i.cube, "genes.parquet"), columns=["ensembl_id"])["ensembl_id"]
u = pd.read_csv(i.universe, sep="\t", dtype={"entrez": str}).set_index("ensembl_id")
selected = groups.assay.isin(settings["droplet_assays"])
variants = snakemake.config["variants"]
if name == "no_testis":
    excluded = {tissue.casefold() for tissue in variants[name]["exclude_tissues"]}
    selected &= ~groups.tissue.str.casefold().isin(excluded)
elif name == "chem_3p_only":
    chemistry = [assay for assay in settings["droplet_assays"] if assay.startswith("10X_3Prime_")]
    if len(chemistry) != 1:
        raise ValueError("Expected one verified 3′ assay")
    selected &= groups.assay.isin(chemistry)
elif name == "no_eye_microglia":
    selected &= ~(groups.tissue.eq("Eye") & groups.cell_type.eq("microglial cell"))
elif name.startswith("lodo_") and pd.notna(expected.excluded_donor):
    selected &= groups.donor.ne(expected.excluded_donor)
else:
    raise ValueError(f"Unrecognized robustness variant: {name}")

sub = groups.loc[selected]
summary = sub.groupby("cell_type", sort=True).agg(
    n_cells=("n", "sum"), n_donors=("donor", "nunique"),
    tissues=("tissue", lambda values: "|".join(sorted(set(values)))))
summary = summary.loc[summary.n_cells.ge(qc["min_cells_per_group"])
                      & summary.n_donors.ge(variants["primary"]["min_donors"])]
codes = summary.index.get_indexer(sub.cell_type)
retain = codes >= 0
matrix = sparse.csr_matrix((np.ones(retain.sum()), (codes[retain], np.flatnonzero(retain))),
                           shape=(len(summary), len(sub)))
cube = zarr.open_group(i.cube, mode="r")
arrays = [cube[key] for key in STAT_NAMES]
tables = []
detected = expressed = bad = 0
for start in range(0, len(gene_ids), arrays[0].chunks[1]):
    block = slice(start, start + arrays[0].chunks[1])
    stats = [matrix @ array.oindex[sub.index.to_numpy(), block] for array in arrays]
    value, keep, n_detected = specificity(summary.n_cells.to_numpy(), *stats,
                                          qc["gene_min_cells"], qc["gene_min_mean_log"])
    finite = np.isfinite(value).all(axis=1)
    ids = gene_ids.iloc[block].to_numpy()[keep][finite]
    tables.append(pd.DataFrame(value[finite], index=ids, columns=summary.index))
    detected += n_detected
    expressed += int(keep.sum())
    bad += int((~finite).sum())
scores = pd.concat(tables)
eligible = u.loc[u.index.isin(scores.index)]
counts = {"genes": {"input": len(gene_ids), "detected": detected, "expression_eligible": expressed,
                    "nonfinite_specificity": bad, "primary_universe": len(u), "output": len(eligible)},
          "groups": {"input": sub.cell_type.nunique(), "output": len(summary)},
          "cells": {"input": int(sub.n.sum()), "output": int(summary.n_cells.sum())}}
write_json(snakemake.log[0], counts)
actual = [len(gene_ids), detected, expressed, bad, int(sub.n.sum()), int(summary.n_cells.sum()), len(summary)]
if actual != list(expected[["atlas_features", "detected", "expression_eligible", "nonfinite_specificity",
                            "cells_selected", "cells_retained", "groups_retained"]]):
    raise ValueError(f"{name} production specificity differs from the approved audit")
scores = scores.loc[eligible.index]
scores.index = pd.Index(eligible.entrez, name="entrez")
scores.to_parquet(o.specificity)
summary.rename_axis("group").to_csv(o.groups, sep="\t")

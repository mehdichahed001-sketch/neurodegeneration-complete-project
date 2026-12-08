"""Compute audited pooled and sensitivity specificity from the verified cube."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import zarr

from seismic_ts2.io import write_json
from seismic_ts2.specificity import specificity
from seismic_ts2.stats_cube import STAT_NAMES

i, o = snakemake.input, snakemake.output
pooled = snakemake.rule == "specificity"
variants = snakemake.config["variants"]
atlas = snakemake.config["atlas"]
qc = atlas["qc"]
if pooled and json.loads(Path(i.loss_gate).read_text()).get("passed") is not True:
    raise ValueError("Approved stage-specific gene-loss checks must pass")

name = snakemake.wildcards.variant if pooled else snakemake.wildcards.robust_variant
spec = variants[name] if pooled else variants["primary"]
expected = pd.read_csv(i.audit, sep="\t").set_index("variant").loc[name]
groups = pd.read_parquet(Path(i.cube, "groups.parquet"))
gene_ids = pd.read_parquet(Path(i.cube, "genes.parquet"), columns=["ensembl_id"])["ensembl_id"]
selected = groups.assay.isin(atlas["droplet_assays"])
if pooled:
    if spec["assays"] != "droplet":
        raise ValueError("Pooled specificity requires droplet assays")
    # The audited cube contains only droplet rows.
    selected = ~groups.tissue.isin(spec.get("exclude_tissues", []))
elif name == "no_testis":
    excluded = {tissue.casefold() for tissue in variants[name]["exclude_tissues"]}
    selected &= ~groups.tissue.str.casefold().isin(excluded)
elif name == "chem_3p_only":
    chemistry = [assay for assay in atlas["droplet_assays"] if assay.startswith("10X_3Prime_")]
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
keys = spec["group_by"] if pooled else ["cell_type"]
summary = sub.groupby(keys, sort=True).agg(
    n_cells=("n", "sum"), n_donors=("donor", "nunique"),
    tissues=("tissue", lambda values: "|".join(sorted(set(values)))))
summary = summary.loc[summary.n_cells.ge(qc["min_cells_per_group"]) & summary.n_donors.ge(spec["min_donors"])]
categories = pd.Index(sub[keys[0]]) if len(keys) == 1 else pd.MultiIndex.from_frame(sub[keys])
codes = summary.index.get_indexer(categories)
retain = codes >= 0
indicator = sparse.csr_matrix((np.ones(retain.sum()), (codes[retain], np.flatnonzero(retain))),
                              shape=(len(summary), len(sub)))
cube = zarr.open_group(i.cube, mode="r")
arrays = [cube[key] for key in STAT_NAMES]
rows, n = sub.index.to_numpy(), summary.n_cells.to_numpy()
tables = []
detected = expressed = bad = 0
width = 4096 if pooled else arrays[0].chunks[1]
for start in range(0, len(gene_ids), width):
    block = slice(start, start + width)
    stats = [indicator @ array.oindex[rows, block] for array in arrays]
    values, keep, n_detected = specificity(n, *stats, qc["gene_min_cells"], qc["gene_min_mean_log"])
    finite = np.isfinite(values).all(axis=1)
    tables.append(pd.DataFrame(values[finite], index=gene_ids.iloc[block][keep][finite], columns=summary.index))
    detected += n_detected
    expressed += int(keep.sum())
    bad += int((~finite).sum())
scores = pd.concat(tables)
counts = {"genes": {"input": len(gene_ids), "detected": detected},
          "groups": {"input": categories.nunique(dropna=not pooled), "output": len(summary)},
          "cells": {"input": int((groups if pooled else sub).n.sum()), "output": int(n.sum())}}
fields = ["atlas_features", "detected", "expression_eligible", "nonfinite_specificity"]
actual = [len(gene_ids), detected, expressed, bad]
if pooled:
    counts["genes"].update(specificity=expressed, genes_with_nonfinite_scores=bad)
    labels = [" | ".join(label) for label in summary.index] if len(keys) > 1 else summary.index
    if pd.Index(labels).has_duplicates:
        raise ValueError("Nonunique group names")
    scores.columns = labels
    summary = summary.assign(group=labels)
else:
    universe = pd.read_csv(i.universe, sep="\t", dtype={"entrez": str}).set_index("ensembl_id")
    eligible = universe.loc[universe.index.isin(scores.index)]
    counts["genes"].update(expression_eligible=expressed, nonfinite_specificity=bad,
                          primary_universe=len(universe), output=len(eligible))
    fields += ["cells_selected", "cells_retained", "groups_retained"]
    actual += [counts["cells"]["input"], counts["cells"]["output"], len(summary)]
    scores = scores.loc[eligible.index]
    scores.index = pd.Index(eligible.entrez, name="entrez")
    summary = summary.rename_axis("group")
write_json(snakemake.log[0], counts)
if actual != list(expected[fields]):
    raise ValueError(f"{name} production specificity differs from the approved attrition audit")
scores.to_parquet(o.specificity)
summary.to_csv(o.groups, sep="\t")

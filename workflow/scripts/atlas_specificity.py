"""Publish production specificity after the approved gene-loss gate."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import zarr

from seismic_ts2.io import write_json
from seismic_ts2.specificity import specificity
from seismic_ts2.stats_cube import STAT_NAMES

inputs, outputs = snakemake.input, snakemake.output
qc = snakemake.config["atlas"]["qc"]


def variant_specificity():
    gate = json.loads(Path(inputs.loss_gate).read_text())
    if gate.get("passed") is not True:
        raise ValueError("Approved stage-specific gene-loss checks must pass")
    cube = zarr.open_group(inputs.cube, mode="r")
    genes = pd.read_parquet(Path(inputs.cube, "genes.parquet"))
    groups = pd.read_parquet(Path(inputs.cube, "groups.parquet"))
    variant = snakemake.config["variants"][snakemake.wildcards.variant]
    selected = groups
    if variant.get("exclude_tissues"):
        selected = groups.loc[~groups["tissue"].isin(variant["exclude_tissues"])]
    if variant["assays"] != "droplet":
        raise ValueError("This M3 rule supports the three pre-registered droplet variants")
    keys = variant["group_by"]
    summary = selected.groupby(keys, sort=True).agg(
        n_cells=("n", "sum"), n_donors=("donor", "nunique"),
        tissues=("tissue", lambda values: "|".join(sorted(set(values)))))
    summary = summary.loc[(summary["n_cells"] >= qc["min_cells_per_group"])
                          & (summary["n_donors"] >= variant["min_donors"])]
    categories = pd.Index(selected[keys[0]]) if len(keys) == 1 else pd.MultiIndex.from_frame(selected[keys])
    codes = summary.index.get_indexer(categories)
    retain = codes >= 0
    indicator = sparse.csr_matrix((np.ones(int(retain.sum())), (codes[retain], np.flatnonzero(retain))),
                                  shape=(len(summary), len(selected)))
    blocks, masks = [], []
    detected = 0
    for start in range(0, len(genes), 4096):
        chunk = slice(start, min(start + 4096, len(genes)))
        stats = [indicator @ cube[key].oindex[selected.index.to_numpy(), chunk] for key in STAT_NAMES]
        values, keep, passed = specificity(summary["n_cells"].to_numpy(), *stats,
                                           qc["gene_min_cells"], qc["gene_min_mean_log"])
        blocks.append(values)
        masks.append(keep)
        detected += passed
    keep = np.concatenate(masks)
    matrix = np.concatenate(blocks, axis=0)
    stats = {"genes": {"input": len(genes), "detected": detected, "specificity": int(keep.sum()),
                       "genes_with_nonfinite_scores": int((~np.isfinite(matrix)).any(axis=1).sum())},
             "groups": {"input": int(len(set(categories))), "output": len(summary)},
             "cells": {"input": int(groups["n"].sum()), "output": int(summary["n_cells"].sum())}}
    write_json(snakemake.log[0], stats)
    audit = pd.read_csv(inputs.attrition, sep="\t").set_index("variant").loc[snakemake.wildcards.variant]
    actual = stats["genes"]
    if (actual["input"] != audit["atlas_features"] or actual["detected"] != audit["detected"]
            or actual["specificity"] != audit["expression_eligible"]
            or actual["genes_with_nonfinite_scores"] != audit["nonfinite_specificity"]):
        raise ValueError("Production specificity does not reproduce the verified attrition audit")
    finite = np.isfinite(matrix).all(axis=1)
    labels = [" | ".join(label) for label in summary.index] if len(keys) > 1 else summary.index
    if pd.Index(labels).has_duplicates:
        raise ValueError("Nonunique group names")
    table = pd.DataFrame(matrix[finite], index=genes.loc[keep, "ensembl_id"][finite], columns=labels)
    table.to_parquet(outputs.specificity)
    summary.assign(group=labels).to_csv(outputs.groups, sep="\t")
    return stats



variant_specificity()

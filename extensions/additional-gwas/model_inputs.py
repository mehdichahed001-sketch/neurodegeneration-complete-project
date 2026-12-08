"""Align one admitted variant to its own gene universe, retaining the frozen cell groups."""
import pandas as pd

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
specificity = pd.read_parquet(i.specificity)
ledger = pd.read_parquet(i.genes)
ids = ledger.loc[ledger.variant.eq(snakemake.wildcards.variant), "entrez"].astype(str)
if specificity.index.name == "ensembl_id":
    mapping = pd.read_csv(i.map, sep="\t", dtype=str).set_index("ensembl_id").entrez
    keep = specificity.index.isin(mapping.index)
    specificity = specificity.loc[keep]
    specificity.index = pd.Index(mapping.loc[specificity.index], name="entrez")
if not specificity.index.is_unique or not ids.isin(specificity.index).all() or not len(ids):
    raise ValueError("Admitted genes disagree with the specificity matrix")
scores = specificity.loc[ids].rename_axis("entrez")
meta = pd.read_csv(i.groups, sep="\t")
if set(scores.columns) != set(meta.group) or meta.group.duplicated().any():
    raise ValueError("Specificity and released cell groups do not agree")
scores.to_csv(o.specificity, sep="\t")
write_json(snakemake.log[0], {"genes_input": len(specificity), "genes_scored": len(scores),
                             "groups": scores.shape[1], "cells": int(meta.n_cells.sum())})

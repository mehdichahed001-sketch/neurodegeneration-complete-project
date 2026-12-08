"""Prepare identical float64 inputs for streaming and package specificity."""

from pathlib import Path
import gzip
import json

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

from seismic_ts2.io import write_json
from seismic_ts2.specificity import specificity
from seismic_ts2.stats_cube import add_chunk, new_stats, normalize

atlas = snakemake.config["atlas"]
qc = atlas["qc"]
inputs, outputs = snakemake.input, snakemake.output
target = json.loads(Path(inputs.target).read_text())["target_sum"]
genes = pd.Index(pd.read_parquet(inputs.genes)["ensembl_id"])
frames, counts = [], []
for cell_path, count_path, stats_path in zip(inputs.cells, inputs.counts, inputs.stats):
    frame = pd.read_parquet(cell_path)
    frames.append(frame)
    x = sparse.load_npz(count_path)
    with np.load(stats_path) as tissue:
        order = pd.Index(tissue["genes"][:, 0]).get_indexer(genes)
    if (order < 0).any():
        raise ValueError("G1 tissue gene axes do not cover the atlas")
    counts.append(x[:, order])
obs = pd.concat(frames, ignore_index=True)
x = sparse.vstack(counts, format="csr")
if len(obs) != atlas["g1_cells"] or obs["tissue"].nunique() < 5:
    raise ValueError("G1 sampling contract failed")
support = obs.groupby("cell_type", observed=True)["donor"].transform("nunique")
donor_keep = support >= snakemake.config["variants"]["primary"]["min_donors"]
obs = obs.loc[donor_keep].reset_index(drop=True)
counts = x[donor_keep.to_numpy()]
logcounts = normalize(counts.copy(), obs["total"].to_numpy(), target)
cells_per_type = obs.groupby("cell_type", observed=True)["cell_type"].transform("size")
size_keep = cells_per_type.ge(qc["min_cells_per_group"]).to_numpy()
codes, groups = pd.factorize(obs.loc[size_keep, "cell_type"], sort=True)
stats = new_stats(len(groups), len(genes))
add_chunk(stats, logcounts[size_keep], codes)
scores, keep, detected = specificity(*stats, qc["gene_min_cells"], qc["gene_min_mean_log"])

for key, matrix in (("counts", counts), ("logcounts", logcounts)):
    # Level 6 shortens serialization while retaining the same Matrix Market text.
    with gzip.open(outputs[key], "wb", compresslevel=6) as handle:
        mmwrite(handle, matrix.T, precision=17)
genes.to_series(index=None).to_csv(outputs.genes, header=False, index=False)
obs.to_csv(outputs.cells, sep="\t", index=False)
pd.DataFrame(scores, index=genes[keep], columns=groups.to_numpy(dtype=str)).to_parquet(outputs.scores)
write_json(snakemake.log[0], {"cells": {"input": len(x.indptr) - 1, "after_donor_filter": len(obs),
                                       "output": int(size_keep.sum())},
                              "groups": {"output": len(groups)},
                              "genes": {"input": len(genes), "after_detection": detected,
                                        "output": int(keep.sum())}})

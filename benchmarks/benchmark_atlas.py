"""Benchmark atlas QC and aggregation on a complete tissue from the manifest."""

import argparse
import hashlib
import json
from pathlib import Path
from time import perf_counter

import h5py
import numpy as np
import pandas as pd
import yaml

from seismic_ts2.io import atlas_metadata
from seismic_ts2.stats_cube import library_sizes, tissue_stats


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("tissue", help="Tissue key used in the atlas workflow")
args = parser.parse_args()

config = yaml.safe_load(Path("config/analysis.yaml").read_text())["atlas"]
atlas_file, = (name for name in config["files"] if name.split("_TSP")[0] == args.tissue)
target = json.loads(Path("data/stats/qc/global_target.json").read_text())["target_sum"]
sample = pd.read_parquet("data/stats/qc/g1_sample.parquet")
sample_rows = sample.loc[sample.tissue_key.eq(args.tissue), "row"].to_numpy()

with h5py.File(Path("data/raw/atlas") / atlas_file, "r") as handle:
    _, obs, genes = atlas_metadata(handle, config)
    start = perf_counter()
    cells, qc = library_sizes(handle, obs, genes, config)
    qc_seconds = perf_counter() - start
    start = perf_counter()
    groups, stats, sample = tissue_stats(handle, obs, config, cells, target, sample_rows)
    stats_seconds = perf_counter() - start

def digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).view(np.uint8)).hexdigest()

print(json.dumps({
    "tissue": args.tissue, "cell_qc": qc, "groups": len(groups), "genes": len(genes),
    "group_labels": digest(groups.to_numpy(dtype=str)),
    "gene_labels": digest(genes.to_numpy(dtype=str)),
    "cells": digest(pd.util.hash_pandas_object(cells, index=False).to_numpy()),
    "stats": {key: digest(value) for key, value in zip(("n", "S1", "S2", "NZ"), stats)},
    "sample": {key: digest(getattr(sample, key)) for key in ("data", "indices", "indptr")},
    "qc_seconds": qc_seconds, "stats_seconds": stats_seconds,
}, sort_keys=True))

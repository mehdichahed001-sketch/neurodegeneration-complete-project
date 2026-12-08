"""Snakemake entry point for the atlas streaming workflow."""

from pathlib import Path
import json

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
import zarr

from seismic_ts2.io import GROUP_COLUMNS, atlas_metadata, write_json
from seismic_ts2.stats_cube import STAT_NAMES, library_sizes, task_seed, tissue_stats

atlas = snakemake.config["atlas"]
seed = snakemake.config["project"]["seed"]
rule = snakemake.rule
inputs, outputs = snakemake.input, snakemake.output


def merge_cube():
    genes = pd.read_parquet(inputs.genes)
    index = pd.Index(genes["ensembl_id"])
    sizes = []
    for path in inputs.stats:
        with np.load(path) as tissue:
            sizes.append(len(tissue["n"]))
    cube = zarr.open_group(outputs.cube, mode="w")
    for key in STAT_NAMES:
        cube.create_array(key, shape=(sum(sizes), len(genes)),
                          chunks=(min(32, sum(sizes)), min(4096, len(genes))), dtype="f8")
    frames = []
    start = 0
    for path, size in zip(inputs.stats, sizes):
        with np.load(path) as tissue:
            loc = pd.Index(tissue["genes"][:, 0]).get_indexer(index)
            if (loc < 0).any():
                raise ValueError(f"Unresolved tissue gene coverage: {path}")
            for key in STAT_NAMES:
                cube[key][start:start + size] = tissue[key][:, loc]
            groups = pd.DataFrame(tissue["groups"], columns=GROUP_COLUMNS)
            groups["n"] = tissue["n"]
            frames.append(groups)
        start += size
    groups = pd.concat(frames, ignore_index=True)
    genes.to_parquet(Path(outputs.cube, "genes.parquet"), index=False)
    groups.to_parquet(Path(outputs.cube, "groups.parquet"), index=False)
    return {"genes": {"input": len(genes), "output": len(genes)},
            "groups": {"input": sum(sizes), "output": len(groups)},
            "cells": {"input": int(groups["n"].sum()), "output": int(groups["n"].sum())}}


if rule == "cell_qc":
    with h5py.File(inputs.atlas) as handle:
        _, groups, genes = atlas_metadata(handle, atlas)
        cells, cells_qc = library_sizes(handle, groups, genes, atlas)
    cells.to_parquet(outputs.cells, index=False)
    report = {"cells": cells_qc, "genes": {"input": len(genes), "output": len(genes)}}
elif rule == "global_target":
    frames = [pd.read_parquet(path, columns=["row", "total", "eligible"]).query("eligible").assign(tissue_key=tissue)
              for path, tissue in zip(inputs.cells, snakemake.params.tissues)]
    cells = pd.concat(frames, ignore_index=True)
    target = float(cells["total"].median())
    size = atlas["g1_cells"]
    if len(cells) < size or cells["tissue_key"].nunique() < 5 or not np.isfinite(target) or target <= 0:
        raise ValueError("Insufficient eligible data to freeze target and draw the G1 sample")
    by_tissue = cells.groupby("tissue_key", sort=True)
    available_cells = by_tissue.size()
    expected = available_cells * size / len(cells)
    quota = np.minimum(available_cells, np.maximum(1, np.floor(expected).astype(int)))
    while quota.sum() < size:
        available = quota < available_cells
        quota.loc[(expected - quota)[available].idxmax()] += 1
    while quota.sum() > size:
        quota.loc[(quota - expected)[quota > 1].idxmax()] -= 1
    sample = pd.concat([frame.sample(n=int(quota[tissue]), random_state=task_seed(seed, tissue) % (2**32))
                        for tissue, frame in by_tissue], ignore_index=True)
    sample[["tissue_key", "row"]].sort_values(["tissue_key", "row"]).to_parquet(outputs.sample, index=False)
    report = {"target_sum": target, "cells": {"eligible": len(cells), "g1_sample": len(sample)},
              "groups": {"tissues": len(by_tissue), "g1_tissues": int(sample["tissue_key"].nunique())},
              "corrected_library_size_quantiles": {str(p): float(cells["total"].quantile(p))
                                                  for p in (0, .01, .25, .5, .75, .99, 1)}}
    write_json(outputs.target, report)
elif rule == "tissue_stats":
    cells = pd.read_parquet(inputs.cells, columns=["row", "cell_id", "total", "eligible"])
    target = json.loads(Path(inputs.target).read_text())["target_sum"]
    sample = pd.read_parquet(inputs.sample)
    rows = sample.loc[sample["tissue_key"].eq(snakemake.wildcards.tissue), "row"].to_numpy()
    annotation = pd.read_parquet(inputs.genes).set_index("ensembl_id")
    with h5py.File(inputs.atlas) as handle:
        _, obs_groups, genes = atlas_metadata(handle, atlas)
        groups, stats, counts = tissue_stats(handle, obs_groups, atlas, cells, target, rows)
    sparse.save_npz(outputs.sample_counts, counts)
    obs_groups.iloc[rows].assign(total=cells.loc[rows, "total"].to_numpy()).to_parquet(outputs.sample_cells)
    genes = genes.join(annotation[["gene_type"]], on="ensembl_id")
    n, *arrays = stats
    np.savez(outputs.stats, groups=groups.to_numpy(dtype=str),
             genes=genes.astype("string").fillna("").to_numpy(dtype=str), n=n, **dict(zip(STAT_NAMES, arrays)))
    report = {"cells": {"input": len(cells), "output": int(n.sum()), "g1_sample": len(rows)},
              "genes": {"input": len(genes), "output": len(genes), "unannotated": int(genes["gene_type"].isna().sum())},
              "groups": {"output": len(groups)}}
elif rule == "merge_cube":
    report = merge_cube()
else:
    raise ValueError(f"Unknown atlas rule: {rule}")
write_json(snakemake.log[0], report)

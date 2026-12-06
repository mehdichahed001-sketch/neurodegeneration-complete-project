"""Two streaming passes with sparse, additive group statistics."""

import hashlib

import numpy as np
import pandas as pd
from scipy import sparse

from .io import GROUP_COLUMNS, count_matrix, count_rows

STAT_NAMES = ("S1", "S2", "NZ")


def task_seed(seed, task):
    digest = hashlib.sha256(f"{seed}:{task}".encode()).digest()
    return int.from_bytes(digest[:8], "big")


def chunk_ranges(size, chunk_cells):
    for start in range(0, size, chunk_cells):
        yield slice(start, min(start + chunk_cells, size))


def library_sizes(handle, obs_groups, genes, config):
    matrix = count_matrix(handle, config["counts_layer"])
    droplet = obs_groups["assay"].isin(config["droplet_assays"]).to_numpy()
    mito = genes["symbol"].str.startswith("MT-").to_numpy(dtype=bool)
    library = np.full(len(obs_groups), np.nan)
    mito_pct = library.copy()
    for chunk in chunk_ranges(len(obs_groups), config["chunk_cells"]):
        rows = np.flatnonzero(droplet[chunk]) + chunk.start
        if not len(rows):
            continue
        x = count_rows(matrix, rows)
        total = np.asarray(x.sum(axis=1)).ravel()
        mt = np.asarray(x[:, mito].sum(axis=1)).ravel()
        library[rows] = total
        np.divide(100 * mt, total, out=mt, where=total > 0)
        mito_pct[rows] = mt
    eligible = droplet & (library > 0) & (mito_pct <= config["qc"]["max_pct_mito"])
    cells = pd.DataFrame({"row": np.arange(len(obs_groups)), "cell_id": obs_groups.index,
                          "total": library, "pct_mito": mito_pct, "eligible": eligible})
    qc = {"input": len(cells), "droplet": int(droplet.sum()), "eligible": int(eligible.sum()),
          "other_assay": int((~droplet).sum()), "zero_library": int((library == 0).sum()),
          "high_mito": int((mito_pct > config["qc"]["max_pct_mito"]).sum())}
    return cells, qc


def normalize(x, totals, target):
    if not np.all(np.isfinite(totals) & (totals > 0)) or not np.isfinite(target) or target <= 0:
        raise ValueError("Nonpositive or nonfinite normalization totals")
    x.data *= np.repeat(target / totals, np.diff(x.indptr))
    np.log2(x.data + 1, out=x.data)
    return x


def add_chunk(destination, x, codes):
    unique, local_codes = np.unique(codes, return_inverse=True)
    indicator = sparse.csr_matrix((np.ones(len(codes)), (local_codes, np.arange(len(codes)))),
                                  shape=(len(unique), len(codes)))
    n, s1, s2, nz = destination
    n[unique] += np.bincount(local_codes)
    s1[unique] += (indicator @ x).toarray()
    s2[unique] += (indicator @ x.multiply(x)).toarray()
    nz[unique] += (indicator @ (x > 0)).toarray()


def new_stats(n_groups, n_genes):
    return (np.zeros(n_groups, dtype=np.int64),
            *(np.zeros((n_groups, n_genes), dtype=np.float64) for _ in STAT_NAMES))


def tissue_stats(handle, obs_groups, config, cells, target, sample_rows):
    selected = cells.loc[cells["eligible"]]
    rows = selected["row"].to_numpy()
    if not np.array_equal(obs_groups.index.to_numpy()[rows], selected["cell_id"].to_numpy()):
        raise ValueError("Cell IDs differ between atlas passes")
    codes, groups = pd.factorize(pd.MultiIndex.from_frame(obs_groups.iloc[rows][GROUP_COLUMNS]), sort=True)
    matrix = count_matrix(handle, config["counts_layer"])
    stats = new_stats(len(groups), matrix.shape[1])
    totals = selected["total"].to_numpy()
    sample_chunks = []
    for chunk in chunk_ranges(len(rows), config["chunk_cells"]):
        x = count_rows(matrix, rows[chunk])
        selected_in_chunk = np.isin(rows[chunk], sample_rows)
        if selected_in_chunk.any():
            sample_chunks.append(x[selected_in_chunk])
        add_chunk(stats, normalize(x, totals[chunk], target), codes[chunk])
    sample = sparse.vstack(sample_chunks, format="csr") if sample_chunks else sparse.csr_matrix((0, matrix.shape[1]))
    return groups.to_frame(index=False, name=GROUP_COLUMNS), stats, sample

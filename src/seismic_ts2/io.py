"""Read atlas metadata and bounded expression chunks."""

import gzip
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.abc import CSRDataset
from anndata.io import read_elem, sparse_dataset
from scipy import sparse

GROUP_COLUMNS = ["donor", "tissue", "cell_type", "assay", "sex"]


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def count_matrix(handle, layer):
    obj = handle[f"layers/{layer}"]
    if not isinstance(obj, h5py.Group):
        raise ValueError("Expected a sparse corrected-counts layer")
    return sparse_dataset(obj)


def count_rows(matrix, rows):
    """Read selected count rows as float64 CSR, preserving order and multiplicity."""
    if (
        isinstance(matrix, CSRDataset)
        and isinstance(rows, np.ndarray)
        and rows.ndim == 1
        and rows.dtype.kind in "iu"
        and rows.size
        and 0 <= rows[0] <= rows[-1] < matrix.shape[0]
        and np.all(rows[1:] > rows[:-1])
    ):
        start, stop = int(rows[0]), int(rows[-1]) + 1
        if stop - start == rows.size:
            rows = slice(start, stop)
        else:
            # AnnData coalesces consecutive backed CSR rows when indexed by a mask.
            mask = np.zeros(matrix.shape[0], dtype=bool)
            mask[rows] = True
            rows = mask
    x = sparse.csr_matrix(matrix[rows, :], dtype=np.float64)
    if matrix.dtype.kind in "iu":
        invalid = x.data.min(initial=0) < 0
    else:
        invalid = not np.all(np.isfinite(x.data) & (x.data >= 0) & (x.data == np.rint(x.data)))
    if invalid:
        raise ValueError("Corrected counts include non-finite, negative or fractional entries")
    x.sum_duplicates()
    x.eliminate_zeros()
    return x


def atlas_metadata(handle, config):
    obs = read_elem(handle["obs"])
    var = read_elem(handle["var"])
    cols = config["cols"]
    groups = obs.loc[:, [cols[c] for c in GROUP_COLUMNS]].copy()
    groups.columns = GROUP_COLUMNS
    genes = var.loc[:, [cols["ensembl_id"], cols["gene_symbol"]]].copy()
    genes.columns = ["ensembl_id", "symbol"]
    if genes.isna().any().any() or genes["ensembl_id"].duplicated().any():
        raise ValueError("Missing gene metadata or duplicate versioned atlas IDs")
    return obs, groups, genes.reset_index(drop=True)


def read_gencode(path):
    records = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)"', fields[8]))
            records.append((attrs["gene_id"], attrs["gene_name"], attrs["gene_type"], fields[0]))
    frame = pd.DataFrame(records, columns=["ensembl_id", "gencode_symbol", "gene_type", "chromosome"])
    if frame.empty or frame["ensembl_id"].duplicated().any():
        raise ValueError("Empty GTF or duplicate versioned GENCODE IDs")
    return frame.set_index("ensembl_id")


def stable_ids(ids):
    return ids.str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)


def annotate_genes(genes, gencode, hgnc_path):
    genes = genes.join(gencode, on="ensembl_id")
    stable = stable_ids(genes["ensembl_id"])
    hgnc = pd.read_csv(hgnc_path, sep="\t", dtype=str, usecols=["ensembl_gene_id", "entrez_id"])
    pairs = hgnc.dropna()
    unique = pairs.drop_duplicates()
    ambiguous = unique[unique["ensembl_gene_id"].duplicated(keep=False)
                       | unique["entrez_id"].duplicated(keep=False)]
    mapping = unique.drop(index=ambiguous.index).set_index("ensembl_gene_id")["entrez_id"]
    genes["entrez"] = stable.map(mapping).mask(stable.duplicated(keep=False))
    coding = genes["gene_type"].eq("protein_coding")
    autosomal = genes["chromosome"].isin([f"chr{i}" for i in range(1, 23)])
    genes["protein_coding_autosomal"] = coding & autosomal
    version_diff = genes["gene_type"].isna() & stable.isin(stable_ids(gencode.index.to_series()))
    qc = {
        "input": len(genes),
        "gencode_exact": int(genes["gene_type"].notna().sum()),
        "gencode_unmatched": int(genes["gene_type"].isna().sum()),
        "gencode_stable_match_only": int(version_diff.sum()),
        "versions_present": int(genes["ensembl_id"].ne(stable).sum()),
        "atlas_duplicate_stable_ids": int(stable.duplicated(keep=False).sum()),
        "symbol_disagreement": int((genes["gencode_symbol"].notna()
                                    & genes["symbol"].ne(genes["gencode_symbol"])).sum()),
        "hgnc_complete_pairs": len(pairs),
        "hgnc_duplicate_pairs": len(pairs) - len(unique),
        "hgnc_ambiguous_pairs": len(ambiguous),
        "atlas_hgnc_ambiguous": int(stable.isin(ambiguous["ensembl_gene_id"]).sum()),
        "entrez_mapped": int(genes["entrez"].notna().sum()),
        "entrez_unmatched_or_ambiguous": int(genes["entrez"].isna().sum()),
        "protein_coding_autosomal": int((coding & autosomal).sum()),
        "protein_coding_autosomal_entrez": int((coding & autosomal & genes["entrez"].notna()).sum()),
    }
    return genes, qc


def inspect_atlas(path, config, seed):
    with h5py.File(path) as handle:
        obs, groups, genes = atlas_metadata(handle, config)
        arrays = {"X": handle["X"]}
        arrays.update({f"layers/{key}": value for key, value in handle["layers"].items()})
        if "raw/X" in handle:
            arrays["raw/X"] = handle["raw/X"]
        encodings = {}
        for key, obj in arrays.items():
            if isinstance(obj, h5py.Dataset):
                encodings[key] = dict(encoding="dense", shape=list(obj.shape), dtype=str(obj.dtype), nnz=None)
            else:
                encodings[key] = dict(encoding=str(obj.attrs["encoding-type"]),
                                      shape=list(map(int, obj.attrs["shape"])),
                                      dtype=str(obj["data"].dtype), nnz=len(obj["data"]))
        assays = groups["assay"].astype(str)
        droplet = assays.isin(config["droplet_assays"])
        if set(assays) - set(config["droplet_assays"]) - set(config["other_assays"]):
            raise ValueError(f"Unresolved assay labels in {path}: {sorted(set(assays))}")
        if groups.loc[droplet].isna().any().any() or not obs.loc[droplet, "ambient_removal"].eq("decontx").all():
            raise ValueError(f"Missing droplet groups or ambiguous correction in {path}")
        rng = np.random.default_rng(seed)
        candidates = np.flatnonzero(droplet)
        rows = np.sort(rng.choice(candidates, min(32, len(candidates)), replace=False))
        corrected = count_rows(count_matrix(handle, config["counts_layer"]), rows)
        raw = count_rows(count_matrix(handle, "raw_counts"), rows)
        reported = obs.iloc[rows]["total_counts"].to_numpy()
        result = {
            "file": Path(path).name,
            "arrays": encodings,
            "obs_columns": obs.columns.tolist(),
            "var_columns": list(handle["var"].keys()),
            "reference": sorted(map(str, read_elem(handle["var"]["genome"]).unique())),
            "obs_values": {key: sorted(map(str, values.dropna().unique())) for key, values in groups.items()},
            "droplet_counts": groups.loc[droplet, "assay"].value_counts().to_dict(),
            "droplet_labels": sorted(map(str, groups.loc[droplet, "cell_type"].unique())),
            "cells": {"input": len(obs), "droplet": int(droplet.sum()), "sampled": len(rows)},
            "genes": {"input": len(genes), "output": len(genes)},
            "sample_raw_matches_obs": int(np.sum(np.asarray(raw.sum(axis=1)).ravel() == reported)),
            "sample_corrected_matches_obs": int(np.sum(np.asarray(corrected.sum(axis=1)).ravel() == reported)),
            "sample_corrected_nnz": corrected.nnz,
        }
    return result, genes

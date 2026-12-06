"""Measure fixed markers and source metadata in the verified Eye H5AD."""

import csv
import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import yaml

from seismic_ts2.io import atlas_metadata, count_matrix, count_rows, write_json


MARKERS = (
    "P2RY12", "TMEM119", "CX3CR1", "C1QA", "C1QB", "AIF1", "HEXB", "TYROBP",
    "CD163", "MRC1", "LYVE1", "CCR2", "CD14", "RHO", "RLBP1",
)
OCULAR = "microglial cell"
CELL_TYPES = (
    OCULAR, "macrophage", "monocyte", "myeloid leukocyte", "eye photoreceptor cell", "mueller cell",
)


def main():
    with Path("config/inputs.tsv").open(newline="") as handle:
        source = next(row for row in csv.DictReader(handle, delimiter="\t") if row["key"] == "TS2_50850831")
    path = Path("data/raw/atlas", source["filename"])
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "md5").hexdigest()
    if digest != source["md5_expected"] or path.stat().st_size != int(source["bytes"]):
        raise ValueError("Eye payload differs from the frozen manifest")
    atlas = yaml.safe_load(Path("config/analysis.yaml").read_text())["atlas"]

    with h5py.File(path) as handle:
        obs, groups, genes = atlas_metadata(handle, atlas)
        droplet = groups["assay"].isin(atlas["droplet_assays"])
        selected = droplet & groups["cell_type"].isin(CELL_TYPES)
        labels = groups["cell_type"].eq(OCULAR) & droplet
        if not labels.equals(obs["cell_ontology_id"].eq("CL:0000129") & droplet):
            raise ValueError("Eye droplet label and ontology ID disagree")
        metadata = groups.loc[selected, ["cell_type", "donor"]].copy()
        metadata["anatomical_position"] = obs.loc[selected, "anatomical_position"].astype("string").fillna("NA")
        marker_genes = genes.loc[genes["symbol"].isin(MARKERS)]
        if marker_genes["symbol"].duplicated().any() or set(marker_genes["symbol"]) != set(MARKERS):
            raise ValueError("Marker symbols do not map one-to-one to the Eye feature axis")
        marker_genes = marker_genes.set_index("symbol", drop=False).loc[list(MARKERS)]
        columns = genes.set_index("ensembl_id").index.get_indexer(marker_genes["ensembl_id"])
        mito = genes["symbol"].str.startswith("MT-").to_numpy()
        matrix = count_matrix(handle, atlas["counts_layer"])
        rows = np.flatnonzero(selected)
        totals, mito_totals, marker_counts = [], [], []
        for start in range(0, len(rows), 512):
            counts = count_rows(matrix, rows[start:start + 512])
            totals.append(np.asarray(counts.sum(axis=1)).ravel())
            mito_totals.append(np.asarray(counts[:, mito].sum(axis=1)).ravel())
            marker_counts.append(counts[:, columns].toarray())

    library = np.concatenate(totals)
    mito_count = np.concatenate(mito_totals)
    keep = (library > 0) & (100 * mito_count <= atlas["qc"]["max_pct_mito"] * library)
    metadata["eligible"] = keep
    ocular = metadata.loc[metadata["cell_type"].eq(OCULAR)]
    distribution = ocular.groupby(["donor", "anatomical_position"], observed=True).agg(
        droplet_cells=("eligible", "size"), qc_eligible_cells=("eligible", "sum"),
    )
    retained = metadata.loc[keep].reset_index(drop=True)
    raw = np.concatenate(marker_counts)[keep]
    scaled = np.log2(1 + raw * (10_000 / library[keep, None]))
    summaries = []
    strata = (
        ("cell_type", retained.groupby("cell_type", observed=True)),
        ("ocular_donor", retained.loc[retained["cell_type"].eq(OCULAR)].groupby("donor", observed=True)),
        ("ocular_site", retained.loc[retained["cell_type"].eq(OCULAR)].groupby("anatomical_position", observed=True)),
    )
    for level, groups_by_level in strata:
        for group, frame in groups_by_level:
            if frame.empty:
                continue
            for column, marker in enumerate(MARKERS):
                detected = int((raw[frame.index, column] > 0).sum())
                summaries.append((level, group, marker, marker_genes.at[marker, "ensembl_id"],
                                  len(frame), detected, detected / len(frame),
                                  scaled[frame.index, column].mean()))

    output = Path("results/qc")
    output.mkdir(parents=True, exist_ok=True)
    distribution.to_csv(output / "eye_microglia_donor_site.tsv", sep="\t")
    pd.DataFrame(summaries, columns=[
        "stratum", "group", "marker", "ensembl_id", "cells", "detected", "detection_fraction",
        "mean_log2_counts_per_10k_plus_one",
    ]).to_csv(output / "eye_microglia_markers.tsv", sep="\t", index=False, float_format="%.6g")
    write_json("logs/audit_eye_microglia.qc.json", {
        "source": path.name, "md5": digest,
        "cells": {"input": len(obs), "droplet": int(droplet.sum()), "compared": len(metadata),
                  "compared_qc_eligible": len(retained), "ocular": len(ocular),
                  "ocular_qc_eligible": int(ocular["eligible"].sum())},
        "genes": {"input": len(genes), "markers": len(MARKERS)},
        "groups": {"cell_types": len(CELL_TYPES), "ocular_donor_sites": len(distribution)},
    })


if __name__ == "__main__":
    main()

"""Audit aggregate HPA tables and freeze exact identifier overlap without model fitting."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import yaml

HPA = Path("data/raw/central-peripheral")
EXT = Path("data/gwas-extension")
ANCHOR = ("AD_bellenguez2022", "PD_nalls2019", "ALS_vanrheenen2021_EUR")
EXTENSION = ("lbd", "ftd", "hd")
EXPRESSION = "rna_single_nuclei_cell_type.tsv"
LABELS = "rna_single_nuclei_cell_type_cell_types.tsv"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_hpa(member):
    path = HPA / (member + ".zip")
    with ZipFile(path) as archive:
        require(archive.namelist() == [member] and archive.testzip() is None, f"Bad HPA ZIP: {path}")
        entry = archive.getinfo(member)
        raw = archive.read(member)
        with archive.open(member) as handle:
            frame = pd.read_csv(handle, sep="\t")
    info = {"zip_bytes": path.stat().st_size, "zip_sha256": digest(path.read_bytes()),
            "member": member, "member_bytes": len(raw), "member_sha256": digest(raw),
            "member_crc32": f"{entry.CRC:08x}", "columns": frame.columns.tolist()}
    return frame, info


def ids(path, column="entrez", sep="\t"):
    a = pd.read_csv(path, sep=sep, usecols=[column], dtype=str)[column]
    require(a.notna().all() and a.is_unique, f"Invalid ID axis: {path}")
    return set(a)


def raw_ids(path):
    with path.open() as handle:
        header = next(handle).rstrip()
        require(header == "# VERSION = 110", f"Wrong MAGMA raw format: {path}")
        ids = [line.split(maxsplit=1)[0] for line in handle if line.strip() and not line.startswith("#")]
    require(len(set(ids)) == len(ids), f"Duplicate raw MAGMA IDs: {path}")
    return set(ids)


def score_ids(path, gene, score, sep):
    values = pd.read_csv(path, sep=sep, usecols=[gene, score], dtype={gene: str})
    require(values[gene].is_unique and values[gene].notna().all() and np.isfinite(values[score]).all(),
            f"Invalid gene identifiers or scores: {path}")
    return set(values[gene])


def audit(out):
    expression, expr_asset = read_hpa(EXPRESSION)
    labels, labels_asset = read_hpa(LABELS)
    require(expression.columns.tolist() == ["Gene", "Gene name", "Cell type", "nCPM"]
            and labels.columns.tolist() == ["Cell type", "Cell type class"], "Unexpected HPA columns")
    require(len(expression) == 939840 and not expression.isna().any().any()
            and not expression.duplicated(["Gene", "Cell type"]).any()
            and len(labels) == 48 and labels["Cell type"].is_unique and not labels.isna().any().any()
            and set(expression["Cell type"]) == set(labels["Cell type"]), "Unexpected HPA labels or grid")
    require(expression.Gene.str.fullmatch(r"ENSG\d{11}").all()
            and expression.groupby("Gene")["Gene name"].nunique().eq(1).all()
            and expression.groupby("Cell type").size().eq(19580).all()
            and np.isfinite(expression.nCPM).all() and expression.nCPM.ge(0).all(), "Invalid HPA values or IDs")
    zero = set(expression.groupby("Gene").nCPM.max().loc[lambda value: value.eq(0)].index)
    master = ids("data/spec/primary.disease.tsv")
    score_axes = {**dict.fromkeys(ANCHOR, master), **{key: ids(EXT / key / "specificity/primary.tsv")
                                                    for key in EXTENSION}}
    union_axis = set.intersection(*score_axes.values())
    cross = pd.read_csv(EXT / "atlas/full_map.tsv", sep="\t", dtype=str)
    cross = cross.loc[cross.entrez.isin(union_axis)].copy()
    require(len(cross) == len(union_axis) and cross.entrez.is_unique
            and cross.ensembl_id.str.fullmatch(r"ENSG\d{11}\.\d+").all(), "Incomplete or ambiguous crosswalk")
    cross["hpa_ensembl_id"] = cross.ensembl_id.str.replace(r"\.\d+$", "", regex=True)
    require(cross.hpa_ensembl_id.is_unique, "Many-to-one stable Ensembl crosswalk")
    eligible = pd.read_parquet("data/stats/qc/gene_attrition_mapped.parquet")
    primary = eligible.loc[eligible.variant.eq("primary"), "entrez"].astype(str)
    require(primary.is_unique and union_axis.issubset(primary), "Score axis differs from frozen TS2 map")
    axis = pd.read_parquet("data/stats/cube.zarr/genes.parquet").set_index("ensembl_id")
    aligned = axis.loc[cross.ensembl_id]
    require(axis.index.is_unique and aligned.protein_coding_autosomal.all()
            and np.array_equal(aligned.entrez.astype(str), cross.entrez), "TS2 annotation inconsistent with map")
    hpa_ids = set(expression.Gene)
    present = cross.hpa_ensembl_id.isin(hpa_ids)
    shared, absent = cross.loc[present].copy(), cross.loc[~present].copy()
    shared["hpa_all_48_zero"] = shared.hpa_ensembl_id.isin(zero)
    common = set(shared.entrez)
    require(len(common) == 14746 and shared.hpa_all_48_zero.sum() == 77, "Common universe differs from freeze")
    for trait in (*ANCHOR, *EXTENSION):
        prefix = (Path("data/magma") / trait if trait in ANCHOR else EXT / trait / "magma")
        require(common.issubset(score_ids(f"{prefix}.genes.out", "GENE", "ZSTAT", r"\s+"))
                and common.issubset(raw_ids(Path(f"{prefix}.genes.raw"))), f"Missing frozen MAGMA genes: {trait}")
    ctrl = {"T2D_bundled": score_ids("data/magma/T2D_bundled.z.tsv", "entrez", "z", "\t"),
            "LDL_zenodo": score_ids("data/magma/LDL_zenodo.z.tsv", "entrez", "z", "\t"),
            "hpa_archived_scz": score_ids(HPA / "Scz_new.genes.out", "GENE", "ZSTAT", r"\s+")}
    design = yaml.safe_load(Path("exploratory/central-peripheral/design.yaml").read_text())
    marker_ids = expression[["Gene", "Gene name"]].drop_duplicates().groupby("Gene name").size()
    targets = design["controls"]["hpa_markers"]
    require(set(targets).issubset(labels["Cell type"])
            and all(marker_ids.get(marker) == 1 for pair in targets.values() for marker in pair),
            "HPA marker control names or targets are ambiguous")
    central_controls = design["controls"]["genetic"]["hpa_archived_scz"]["pass_any_target"]
    require(set(central_controls).issubset(labels["Cell type"]), "HPA genetic control labels differ")
    ts2_labels = pd.read_csv("data/spec/primary.groups.tsv", sep="\t").set_index("group")
    assays = yaml.safe_load(Path("config/analysis.yaml").read_text())["atlas"]["droplet_assays"]
    groups = pd.read_parquet("data/stats/cube.zarr/groups.parquet")
    retained = groups.loc[groups.cell_type.isin(ts2_labels.index) & groups.assay.isin(assays)]
    totals = retained.groupby("cell_type").agg(n_cells=("n", "sum"), n_donors=("donor", "nunique"))
    require(len(ts2_labels) == len(totals) == 147 and ts2_labels.index.is_unique
            and np.array_equal(totals.loc[ts2_labels.index], ts2_labels[["n_cells", "n_donors"]]),
            "Frozen TS2 labels or group counts differ")
    labels["gene_rows"] = labels["Cell type"].map(expression.groupby("Cell type").size())
    labels["zero_nCPM_rows"] = labels["Cell type"].map(expression.loc[expression.nCPM.eq(0)].groupby("Cell type").size())
    labels["zero_nCPM_rows"] = labels["zero_nCPM_rows"].fillna(0).astype(int)
    out.mkdir(parents=True, exist_ok=True)
    shared.sort_values("hpa_ensembl_id").to_csv(out / "common_genes.tsv", sep="\t", index=False)
    absent.sort_values("hpa_ensembl_id").to_csv(out / "hpa_unmatched.tsv", sep="\t", index=False)
    labels.to_csv(out / "hpa_labels.tsv", sep="\t", index=False)
    qc = {"expression": expr_asset, "label_file": labels_asset, "hpa_rows": len(expression),
          "hpa_genes": len(hpa_ids), "hpa_labels": len(labels), "hpa_class_counts": labels["Cell type class"].value_counts().to_dict(),
          "hpa_value_min": float(expression.nCPM.min()), "hpa_value_max": float(expression.nCPM.max()),
          "hpa_zero_values": int(expression.nCPM.eq(0).sum()), "hpa_all_zero_genes": len(zero),
          "duplicate_gene_label_pairs": 0, "missing_values": 0, "nonfinite_values": 0,
          "frozen_axis_genes": {key: len(value) for key, value in score_axes.items()},
          "all_six_scored_ts2_genes": len(union_axis), "hpa_unmatched": len(absent), "common_genes": len(common),
          "common_all_zero_hpa_genes": int(shared.hpa_all_48_zero.sum()),
          "ts2_primary": {"labels": len(ts2_labels), "donors": int(retained.donor.nunique()),
                          "cells": int(retained.n.sum())},
          "original_axis_losses": {key: {"n": len(value)-len(common), "fraction": 1-len(common)/len(value)}
                                   for key, value in score_axes.items()},
          "control_overlap": {key: {"scored": len(value), "shared": len(value & common)}
                              for key, value in ctrl.items()}, "models_fit": 0}
    (out / "intake.qc.json").write_text(json.dumps(qc, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    audit(parser.parse_args().output)

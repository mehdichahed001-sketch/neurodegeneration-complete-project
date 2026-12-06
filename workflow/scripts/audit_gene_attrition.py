"""Diagnose gene attrition from the verified cube without publishing specificity scores."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import zarr

from seismic_ts2.io import stable_ids, write_json
from seismic_ts2.specificity import specificity
from seismic_ts2.stats_cube import STAT_NAMES


def variant_specs(group_table, donors, settings, droplet_assays):
    for name, entry in settings.items():
        spec = settings.get(entry.get("from"), {}) | entry
        selected = group_table["assay"].isin(droplet_assays)
        if spec["assays"] == "droplet_3p":
            three_prime = [assay for assay in droplet_assays if assay.startswith("10X_3Prime_")]
            if len(three_prime) != 1:
                raise ValueError("Could not identify the verified droplet 3′ assay")
            selected &= group_table["assay"].isin(three_prime)
        elif spec["assays"] != "droplet":
            raise ValueError(f"Unsupported assay definition: {spec['assays']}")
        for tissue in spec.get("exclude_tissues", []):
            matching = group_table.loc[group_table["tissue"].str.casefold() == tissue.casefold(), "tissue"].unique()
            if len(matching) != 1:
                raise ValueError(f"Could not resolve excluded tissue: {tissue}")
            selected &= group_table["tissue"] != matching[0]
        if spec.get("leave_one_donor_out"):
            for donor in donors:
                yield f"{name}_{donor}", spec, selected & (group_table["donor"] != donor), donor
        else:
            yield name, spec, selected, ""
    # The approved ocular protocol is recorded separately from analysis.yaml.
    ocular = group_table["tissue"].eq("Eye") & group_table["cell_type"].eq("microglial cell")
    if not ocular.any():
        raise ValueError("Approved ocular exclusion matches no base groups")
    yield "no_eye_microglia", settings["primary"], ~ocular, ""


def group_aggregation(groups, spec, selected, min_cells):
    keys = spec["group_by"]
    subset = groups.loc[selected]
    summary = subset.groupby(keys, sort=True).agg(cells=("n", "sum"), donors=("donor", "nunique"))
    eligible = summary.loc[(summary["cells"] >= min_cells) & (summary["donors"] >= spec["min_donors"])]
    labels = pd.Index(subset[keys[0]]) if len(keys) == 1 else pd.MultiIndex.from_frame(subset[keys])
    codes = eligible.index.get_indexer(labels)
    keep = codes >= 0
    rows = subset.index.to_numpy()[keep]
    indicator = sparse.csr_matrix((np.ones(len(rows)), (codes[keep], rows)),
                                  shape=(len(eligible), len(groups)))
    counts = {"cells_before_variant": int(groups["n"].sum()), "cells_selected": int(subset["n"].sum()),
              "cells_retained": int(eligible["cells"].sum()), "groups_selected": len(summary),
              "groups_retained": len(eligible)}
    return indicator, rows, eligible["cells"].to_numpy(), counts


def summarize_features(genes, status, hgnc):
    usable = status == "usable"
    detected = usable | (status == "nonfinite_specificity") | (status == "below_mean")
    expressed = usable | (status == "nonfinite_specificity")
    coding = genes["gene_type"].eq("protein_coding").to_numpy()
    autosomal_coding = genes["protein_coding_autosomal"].to_numpy()
    ids = genes["entrez"].astype("string")
    valid = ids.str.fullmatch(r"[1-9]\d*").fillna(False).to_numpy(dtype=bool)
    stable = stable_ids(genes["ensembl_id"])
    pairs = hgnc.dropna().drop_duplicates()
    ambiguous_pairs = pairs["ensembl_gene_id"].duplicated(keep=False) | pairs["entrez_id"].duplicated(keep=False)
    ambiguous = stable.duplicated(keep=False) | stable.isin(pairs.loc[ambiguous_pairs, "ensembl_gene_id"])
    eligible = usable & autosomal_coding
    collision = ids.where(eligible & valid).duplicated(keep=False).to_numpy() & valid
    if np.any(ambiguous & valid):
        raise ValueError("Ambiguous HGNC or atlas IDs escaped annotation filtering")
    mapped = eligible & valid & ~collision
    return pd.DataFrame({
        "atlas_features": 1,
        "missing_cube_feature": status == "missing_cube_feature",
        "invalid_cube_stats": status == "invalid_cube_stats",
        "below_detection": status == "below_detection",
        "detected": detected,
        "below_mean": status == "below_mean",
        "expression_eligible": expressed,
        "nonfinite_specificity": status == "nonfinite_specificity",
        "finite_specificity": usable,
        "non_protein_coding": usable & ~coding,
        "protein_coding_non_autosomal": usable & coding & ~autosomal_coding,
        "mapping_eligible": eligible,
        "mapping_missing_hgnc_ensembl": eligible & ~valid & ~ambiguous & ~stable.isin(hgnc["ensembl_gene_id"]),
        "mapping_missing_hgnc_entrez": eligible & ~valid & ~ambiguous & stable.isin(hgnc["ensembl_gene_id"])
                                      & ~stable.isin(pairs["ensembl_gene_id"]),
        "mapping_invalid_or_unresolved": eligible & ~valid & ~ambiguous & stable.isin(pairs["ensembl_gene_id"]),
        "mapping_ambiguous": eligible & (ambiguous | collision),
        "uniquely_mapped": mapped,
    })


def audit():
    inputs, outputs = snakemake.input, snakemake.output
    atlas = snakemake.config["atlas"]
    cutoff = atlas["qc"]
    if json.loads(Path(inputs.g1).read_text()).get("passed") is not True:
        raise ValueError("Production G1 must pass before the cube attrition audit")
    inspection = json.loads(Path(inputs.inspection).read_text())
    donors = sorted({donor for tissue in inspection["atlas"].values() for donor in tissue["obs_values"]["donor"]})
    groups = pd.read_parquet(Path(inputs.cube, "groups.parquet"))
    annotations = pd.read_parquet(inputs.annotations)
    cube_ids = pd.read_parquet(Path(inputs.cube, "genes.parquet"), columns=["ensembl_id"])["ensembl_id"]
    axis = pd.Index(annotations["ensembl_id"])
    positions = axis.get_indexer(cube_ids)
    if axis.hasnans or cube_ids.hasnans or cube_ids.duplicated().any() or (positions < 0).any():
        raise ValueError("Invalid or unexpected gene identifiers on the audit axes")
    hgnc = pd.read_csv(inputs.hgnc, sep="\t", dtype=str, usecols=["ensembl_gene_id", "entrez_id"])
    cube = zarr.open_group(inputs.cube, mode="r")
    arrays = [cube[key] for key in STAT_NAMES]
    if any(array.shape != (len(groups), len(cube_ids)) or array.dtype != np.float64 for array in arrays):
        raise ValueError("Cube array shape or dtype does not match the audit axes")
    report["genes"] = {"input": len(axis), "cube": len(cube_ids)}
    report["groups"] = {"input": len(groups)}
    report["cells"] = {"input": int(groups["n"].sum())}
    report["donors"] = {"atlas": donors, "cube": sorted(groups["donor"].unique())}

    variants = {}
    for name, spec, selected, donor in variant_specs(groups, donors, snakemake.config["variants"],
                                                     atlas["droplet_assays"]):
        indicator, rows, n, counts = group_aggregation(groups, spec, selected, cutoff["min_cells_per_group"])
        variants[name] = (indicator, rows, n, np.full(len(axis), "missing_cube_feature", dtype="U24"), counts, donor)

    base_n = groups["n"].to_numpy()[:, None]
    for start in range(0, len(cube_ids), arrays[0].chunks[1]):
        chunk = slice(start, start + arrays[0].chunks[1])
        s1, s2, nz = [array[:, chunk] for array in arrays]
        invalid = (~np.isfinite(s1) | ~np.isfinite(s2) | ~np.isfinite(nz)
                   | (s1 < 0) | (s2 < 0) | (nz < 0) | (nz > base_n) | (nz != np.floor(nz)))
        for indicator, rows, n, status, _, _ in variants.values():
            valid = ~invalid[rows].any(axis=0)
            locations = positions[chunk]
            status[locations[~valid]] = "invalid_cube_stats"
            retained_stats = [indicator @ array[:, valid] for array in (s1, s2, nz)]
            scores, eligible, _ = specificity(n, *retained_stats, cutoff["gene_min_cells"],
                                               cutoff["gene_min_mean_log"])
            detected = retained_stats[2].sum(axis=0) >= cutoff["gene_min_cells"]
            checked = locations[valid]
            status[checked[~detected]] = "below_detection"
            status[checked[detected & ~eligible]] = "below_mean"
            status[checked[eligible]] = np.where(np.isfinite(scores).all(axis=1), "usable", "nonfinite_specificity")

    summaries, biotypes, mapped = [], [], []
    for name, (_, _, _, status, counts, donor) in variants.items():
        by_feature = summarize_features(annotations, status, hgnc)
        biotypes.append(by_feature.groupby(annotations["gene_type"].fillna("unannotated"), sort=True)
                        .sum().reset_index().assign(variant=name))
        totals = by_feature.sum().to_dict()
        summaries.append({"variant": name, "excluded_donor": donor, **counts, **totals})
        mapped.append(annotations.loc[by_feature["uniquely_mapped"], ["entrez"]].assign(variant=name))
    summary = pd.DataFrame(summaries)
    summary["full_axis_loss_fraction"] = 1 - summary["expression_eligible"] / summary["atlas_features"]
    summary["cube_technical_loss_fraction"] = (
        (summary["missing_cube_feature"] + summary["invalid_cube_stats"]) / summary["atlas_features"]
    )
    summary["specificity_technical_loss_fraction"] = (
        summary["nonfinite_specificity"] / summary["expression_eligible"].replace(0, np.nan)
    )
    summary["mapping_loss_fraction"] = (
        (summary["mapping_eligible"] - summary["uniquely_mapped"]) / summary["mapping_eligible"].replace(0, np.nan)
    )
    summary.to_csv(outputs.summary, sep="\t", index=False)
    pd.concat(biotypes, ignore_index=True).set_index(["variant", "gene_type"]).to_csv(outputs.biotypes, sep="\t")
    pd.concat(mapped, ignore_index=True).to_parquet(outputs.mapped, index=False)
    report["variants"] = summaries
    report["status"] = "diagnostic_complete"


report = {"status": "incomplete"}
try:
    audit()
finally:
    write_json(snakemake.log[0], report)

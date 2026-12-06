"""Measure provisional MAGMA ID coverage without building an enrichment universe."""

import pandas as pd

from seismic_ts2.io import write_json

report = {"status": "incomplete"}
try:
    mapped = pd.read_parquet(snakemake.input.mapped)
    if mapped.duplicated(["variant", "entrez"]).any():
        raise ValueError("Duplicated Entrez IDs in attrition audit")
    traits = {}
    for trait, path in zip(snakemake.params.traits, snakemake.input.magma, strict=True):
        ids = pd.read_csv(path, sep=r"\s+", usecols=["GENE"], dtype={"GENE": "string"})["GENE"]
        if ids.empty or not ids.str.fullmatch(r"[1-9]\d*").fillna(False).all() or ids.duplicated().any():
            raise ValueError(f"{trait} has invalid or duplicated MAGMA Entrez IDs")
        traits[trait] = pd.Index(ids)
    rows = []
    for variant, genes in mapped.groupby("variant", sort=False):
        eligible = pd.Index(genes["entrez"])
        shared = eligible
        for trait, ids in traits.items():
            observed = eligible.intersection(ids)
            shared = shared.intersection(observed)
            rows.append((variant, trait, len(eligible), len(observed)))
        rows.append((variant, "common_disease_universe", len(eligible), len(shared)))
    coverage = pd.DataFrame(rows, columns=["variant", "stage", "input", "output"])
    coverage["lost"] = coverage["input"] - coverage["output"]
    coverage["loss_fraction"] = coverage["lost"] / coverage["input"]
    coverage.to_csv(snakemake.output[0], sep="\t", index=False)
    report["genes"] = coverage.to_dict("records")
    report["status"] = "diagnostic_complete"
finally:
    write_json(snakemake.log[0], report)

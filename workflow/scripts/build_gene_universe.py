"""Join atlas annotations and all disease MAGMA outputs for M5."""

import pandas as pd

from seismic_ts2.genes import genes_for_universe
from seismic_ts2.io import write_json

report = {"status": "blocked"}
try:
    annotations = pd.read_parquet(snakemake.input.annotations)
    specificity = pd.read_parquet(snakemake.input.specificity)
    traits = {}
    for trait, path in zip(snakemake.params.traits, snakemake.input.magma, strict=True):
        ids = pd.read_csv(path, sep=r"\s+", usecols=["GENE"], dtype={"GENE": "string"})["GENE"]
        if ids.empty or not ids.str.fullmatch(r"[1-9]\d*").fillna(False).all() or ids.duplicated().any():
            raise ValueError(f"{trait} has invalid or duplicated MAGMA Entrez IDs")
        traits[trait] = pd.Index(ids)
    universe, scores, stages = genes_for_universe(specificity, annotations, traits)
    counts = pd.DataFrame(stages, columns=["stage", "input", "output"])
    counts["lost"] = counts["input"] - counts["output"]
    counts["loss_fraction"] = counts["lost"] / counts["input"].where(counts["input"] > 0, 1)
    report["genes"] = counts.to_dict("records")
    # Biotype and chromosome define eligibility. The limits apply to mapping and score overlap.
    governed = counts.loc[~counts["stage"].isin(["atlas_specificity", "protein_coding_autosomal"])]
    if universe.empty or (governed["loss_fraction"] > 0.10).any():
        raise ValueError("Common gene universe is empty or atlas gene loss exceeds 10% in mapping or score overlap")
    universe.to_csv(snakemake.output.universe, sep="\t", index=False)
    scores.to_csv(snakemake.output.specificity, sep="\t", na_rep="NA")
    counts.to_csv(snakemake.output.overlap, sep="\t", index=False)
    report["status"] = "gene_universe_complete"
except Exception as error:
    report["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], report)

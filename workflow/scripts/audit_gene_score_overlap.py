"""Measure provisional MAGMA ID coverage without building an enrichment universe."""

import pandas as pd

from seismic_ts2.io import write_json


def coverage_record(variant, stage, eligible, locations, supported, scored):
    expected = eligible.intersection(supported)
    observed = eligible.intersection(scored)
    unexpected = len(expected.difference(observed))
    return {
        "variant": variant, "stage": stage, "input": len(eligible), "output": len(observed),
        "lost": len(eligible) - len(observed),
        "loss_fraction": (len(eligible) - len(observed)) / len(eligible),
        "in_reference_gene_locations": len(eligible.intersection(locations)),
        "with_preflight_snp_support": len(expected),
        "supported_without_score": unexpected,
        "supported_without_score_fraction": unexpected / len(expected) if len(expected) else None,
        "scored_without_preflight_support": len(observed.difference(expected)),
    }


report = {"status": "incomplete"}
try:
    mapped = pd.read_parquet(snakemake.input.mapped)
    summary = pd.read_csv(snakemake.input.attrition, sep="\t").set_index("variant")
    observed_counts = mapped.groupby("variant").size().sort_index()
    expected_counts = summary["uniquely_mapped"].sort_index()
    if mapped.duplicated(["variant", "entrez"]).any() or not observed_counts.equals(expected_counts):
        raise ValueError("Mapped Entrez IDs are duplicated or disagree with variant attrition counts")
    traits = {}
    for trait, path, preflight in zip(snakemake.params.traits, snakemake.input.magma,
                                      snakemake.input.coverage, strict=True):
        ids = pd.read_csv(path, sep=r"\s+", usecols=["GENE"], dtype={"GENE": "string"})["GENE"]
        if ids.empty or not ids.str.fullmatch(r"[1-9]\d*").fillna(False).all() or ids.duplicated().any():
            raise ValueError(f"{trait} has invalid or duplicated MAGMA Entrez IDs")
        windows = pd.read_csv(preflight, sep="\t", usecols=["entrez", "common_exact_snps"],
                              dtype={"entrez": "string", "common_exact_snps": "int64"})
        if (windows.empty or windows["entrez"].isna().any() or windows["entrez"].duplicated().any()
                or windows["common_exact_snps"].lt(0).any()):
            raise ValueError(f"{trait} has invalid or duplicated gene window records")
        traits[trait] = (
            pd.Index(windows["entrez"]),
            pd.Index(windows.loc[windows["common_exact_snps"] > 0, "entrez"]),
            pd.Index(ids),
        )
    rows = []
    for variant, genes in mapped.groupby("variant", sort=False):
        eligible = pd.Index(genes["entrez"])
        joint_locations = joint_supported = joint_scored = eligible
        for trait, (locations, supported, scored) in traits.items():
            rows.append(coverage_record(variant, trait, eligible, locations, supported, scored))
            joint_locations = joint_locations.intersection(locations)
            joint_supported = joint_supported.intersection(supported)
            joint_scored = joint_scored.intersection(scored)
        rows.append(coverage_record(variant, "common_disease_universe", eligible, joint_locations,
                                    joint_supported, joint_scored))
    coverage = pd.DataFrame(rows)
    coverage.to_csv(snakemake.output[0], sep="\t", index=False)
    report["genes"] = rows
    report["status"] = "diagnostic_complete"
finally:
    write_json(snakemake.log[0], report)

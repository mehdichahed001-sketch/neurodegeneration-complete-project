"""Verify approved stage denominators and reconcile excluded primary Entrez IDs."""

from pathlib import Path
import json

import pandas as pd

from seismic_ts2.io import write_json


def unique_index(values, key):
    index = pd.Index(values)
    if index.empty or index.hasnans or index.has_duplicates:
        raise ValueError(f"Empty, missing or duplicate identifiers for {key}")
    return index


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(inputs, outputs, traits, limit, qc):
    require(json.loads(Path(inputs.g1).read_text()).get("passed") is True, "Production G1 is required")
    summary = pd.read_csv(inputs.summary, sep="\t").set_index("variant", verify_integrity=True)
    by_type = pd.read_csv(inputs.biotypes, sep="\t")
    require(not by_type.duplicated(["variant", "gene_type"]).any(), "Duplicate variant biotype counts")
    sums = by_type.groupby("variant").sum(numeric_only=True)
    require(sums.index.symmetric_difference(summary.index).empty, "Variant and biotype axes differ")
    pd.testing.assert_frame_equal(sums, summary.loc[sums.index, sums.columns])
    annotated = pd.read_parquet(inputs.annotations, columns=["ensembl_id", "entrez"])
    axis = unique_index(annotated["ensembl_id"], "verified atlas")
    cube = unique_index(pd.read_parquet(Path(inputs.cube, "genes.parquet"), columns=["ensembl_id"])["ensembl_id"],
                        "cube")
    require(cube.difference(axis).empty and summary["atlas_features"].eq(len(axis)).all()
            and summary["missing_cube_feature"].eq(len(axis.difference(cube))).all(), "Cube denominator mismatch")
    for total, parts in {
        "atlas_features": ["missing_cube_feature", "invalid_cube_stats", "below_detection", "detected"],
        "detected": ["below_mean", "expression_eligible"],
        "expression_eligible": ["nonfinite_specificity", "finite_specificity"],
        "finite_specificity": ["non_protein_coding", "protein_coding_non_autosomal", "mapping_eligible"],
        "mapping_eligible": list(sums.filter(regex=r"^mapping_").columns.drop("mapping_eligible")) + ["uniquely_mapped"],
    }.items():
        require(summary[total].eq(summary[parts].sum(axis=1)).all(), f"Attrition totals disagree at {total}")
    mapped = pd.read_parquet(inputs.mapped)
    require(set(mapped["variant"]) == set(summary.index), "Incomplete mapped variant axis")
    coverage = pd.read_csv(inputs.overlap, sep="\t").set_index(["variant", "stage"], verify_integrity=True)
    expected_coverage = pd.MultiIndex.from_product([summary.index, [*traits, "common_disease_universe"]],
                                                   names=coverage.index.names)
    require(coverage.index.symmetric_difference(expected_coverage).empty, "Incomplete score audit")
    locations, supports, scores = {}, {}, {}
    for trait, gene_path, coverage_path in zip(traits, inputs.magma, inputs.windows, strict=True):
        genes = pd.read_csv(gene_path, sep=r"\s+", usecols=["GENE"], dtype={"GENE": str})
        preflight = pd.read_csv(coverage_path, sep="\t", usecols=["entrez", "common_exact_snps"],
                                dtype={"entrez": str})
        scores[trait] = unique_index(genes["GENE"], trait)
        locations[trait] = unique_index(preflight["entrez"], f"{trait} reference windows")
        supports[trait] = pd.Index(preflight.loc[preflight["common_exact_snps"] > 0, "entrez"])

    records = []

    def record(variant, stage, denominator, lost):
        require(0 <= lost <= denominator and denominator > 0, f"Invalid denominator for {variant}/{stage}")
        records.append({"variant": variant, "stage": stage, "input": int(denominator), "lost": int(lost),
                        "loss_fraction": lost / denominator, "passed": lost / denominator <= limit})

    for variant, row in summary.iterrows():
        record(variant, "cube", row.atlas_features, row.missing_cube_feature + row.invalid_cube_stats)
        record(variant, "specificity", row.expression_eligible, row.nonfinite_specificity)
        record(variant, "mapping", row.mapping_eligible, row.mapping_eligible - row.uniquely_mapped)
        eligible = unique_index(mapped.loc[mapped["variant"].eq(variant), "entrez"].astype(str), variant)
        require(len(eligible) == row.uniquely_mapped, f"Mapping denominator mismatch for {variant}")
        joint_locations = joint_support = joint_scores = eligible
        for trait in traits:
            joint_locations = joint_locations.intersection(locations[trait])
            joint_support = joint_support.intersection(supports[trait])
            joint_scores = joint_scores.intersection(scores[trait])
        for stage, ref, support, scored in (
            *((trait, locations[trait], supports[trait], scores[trait]) for trait in traits),
            ("common_disease_universe", joint_locations, joint_support, joint_scores),
        ):
            ref, support, scored = (eligible.intersection(ids) for ids in (ref, support, scored))
            lost = len(eligible) - len(scored)
            expected = {"input": len(eligible), "output": len(scored), "lost": lost,
                        "in_reference_gene_locations": len(ref), "with_preflight_snp_support": len(support),
                        "supported_without_score": len(support.difference(scored)),
                        "scored_without_preflight_support": len(scored.difference(support))}
            require(all(coverage.loc[(variant, stage), column] == count for column, count in expected.items()),
                    f"Score coverage differs from source files for {variant}/{stage}")
            record(variant, stage, len(eligible), lost)
        if variant == "primary":
            excluded = eligible.difference(joint_scores)
            ledger = annotated.loc[annotated["entrez"].isin(excluded), ["ensembl_id", "entrez"]].copy()
            require(len(ledger) == len(excluded) and not ledger.entrez.duplicated().any(),
                    "Primary exclusions cannot be reconciled to unique Ensembl IDs")
            for trait in traits:
                ledger[f"{trait}_scored"] = ledger.entrez.isin(scores[trait])
                ledger[f"{trait}_preflight_supported"] = ledger.entrez.isin(supports[trait])
            ledger["in_reference_gene_locations"] = ledger.entrez.isin(joint_locations)
            ledger["reason"] = "missing_supported_score"
            ledger.loc[~ledger.entrez.isin(joint_support), "reason"] = "no_eligible_snp_in_one_or_more_traits"
            ledger.loc[~ledger.in_reference_gene_locations, "reason"] = "absent_reference_gene_location"
    qc["stages"] = records
    qc["primary_exclusion_reasons"] = ledger.reason.value_counts().to_dict()
    require(all(row["passed"] for row in records), "Approved 10% gene-loss limit exceeded")
    pd.DataFrame(records).to_csv(outputs.stages, sep="\t", index=False)
    ledger.sort_values("ensembl_id").to_csv(outputs.exclusions, sep="\t", index=False)
    qc["passed"] = True
    write_json(outputs.gate, qc)


report = {"passed": False, "limit": snakemake.params.limit}
try:
    verify(snakemake.input, snakemake.output, snakemake.params.traits, snakemake.params.limit, report)
except Exception as error:
    report["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], report)

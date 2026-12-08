"""Freeze the admission list before any extension gene scoring."""

import hashlib
import json
from pathlib import Path
import subprocess

RUNTIME = Path("data/gwas-extension")
EXTENSION = Path("exploratory/gwas-extension")
ANCHOR = "cb15d2527d705e017b6b3f41e3bd5deebd59430f"
ANCHOR_FILES = [
    "config/analysis.yaml", "results/qc/gates_passed.flag", "results/qc/g1_passed.json",
    "results/qc/g1_production_failure.json", "results/qc/g2_controls.json",
    "results/qc/gene_loss_passed.json", "results/qc/gene_loss_denominators.tsv",
    "results/qc/primary_score_exclusions.tsv", "results/qc/control_associations.tsv",
    "results/qc/track_b_equivalence.json", "results/qc/gene_attrition.tsv",
    "docs/GENE_LOSS_AMENDMENT.md",
]
ASSETS = [
    "ref/bin/magma", "ref/g1000_eur.bed", "ref/g1000_eur.bim", "ref/g1000_eur.fam",
    "ref/NCBI37.3.gene.loc", "data/magma/g1000_35_10.genes.annot",
    "data/universe.tsv", "data/stats/qc/gene_attrition_mapped.parquet",
    "data/raw/metadata/gene_annotations.parquet",
    "data/spec/primary.parquet", "data/spec/primary.groups.tsv",
    "data/spec/paper_defaults.parquet", "data/spec/paper_defaults.groups.tsv",
    "data/spec/fine.parquet", "data/spec/fine.groups.tsv",
]
ACCESSIONS = {"lbd": "GCST90001390", "ftd": "10.5522/04/25600692.v1", "hd": "GCST90565350"}


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def anchored_files():
    for path in ANCHOR_FILES:
        frozen = subprocess.check_output(["git", "show", f"{ANCHOR}:{path}"])
        if Path(path).read_bytes() != frozen:
            raise ValueError(f"Anchored file changed: {path}")
    for name in ("g1_passed", "g2_controls", "gene_loss_passed", "track_b_equivalence"):
        if json.loads(Path(f"results/qc/{name}.json").read_text())["passed"] is not True:
            raise ValueError(f"Mandatory anchor gate failed: {name}")
    return {path: sha256(path) for path in ANCHOR_FILES}


def main():
    target = EXTENSION / "admission_manifest.json"
    if target.exists() or any(RUNTIME.glob("*/magma.genes.out")):
        raise ValueError("Manifest must be created once before scoring")
    record = {
        "anchor_commit": ANCHOR, "anchored_evidence_sha256": anchored_files(),
        "analysis_assets_sha256": {file: sha256(file) for file in ASSETS +
            [str(path) for path in sorted((RUNTIME / "atlas").glob("*")) if path.is_file()]},
        "extension_protocol_sha256": sha256(EXTENSION / "PROTOCOL.md"),
        "ftd_amendment_sha256": sha256(EXTENSION / "FTD_AMENDMENT.md"),
        "eligible_endpoints": [], "endpoints": {},
        "held_phenotypes_without_named_eligible_release": ["ataxias", "5q SMA"],
    }
    for key, accession in ACCESSIONS.items():
        path = Path(f"logs/gwas-extension/{key}.admission.qc.json")
        data = json.loads(path.read_text())
        if data["trait"] != key or data["status"] not in {"input_qc_passed", "blocked"}:
            raise ValueError("Every named endpoint requires a completed admission audit")
        endpoint = {"accession": accession, "admission_qc_sha256": sha256(path), **data}
        if data["status"] == "input_qc_passed":
            if sha256(RUNTIME / key / "input.pval") != data["sha256"]:
                raise ValueError("SNP input changed after admission QC")
            record["eligible_endpoints"].append(key)
        record["endpoints"][key] = endpoint
    with target.open("x") as output:
        output.write(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()

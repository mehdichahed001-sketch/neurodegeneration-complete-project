"""Promote a common-variant MAGMA input only after independent coverage QC."""

import hashlib
import json
import shutil
from pathlib import Path

from seismic_ts2.gwas import GWAS_COLUMNS
from seismic_ts2.io import write_json

settings = snakemake.config["common_variant_diagnostic"]
trait = snakemake.wildcards.trait
details = snakemake.config["traits"][trait]
_, sample_fields = GWAS_COLUMNS[details["input_key"]]
audit = json.loads(Path(snakemake.input.qc).read_text())
qc = {"trait": trait, "status": "blocked"}
try:
    eligible = audit["eligible_common"]
    unmatched = audit["unmatched_common"]
    matched = audit["exact_matches"]
    expected = audit["magma_candidate"]
    limit = settings["max_unmatched_fraction"]
    qc.update(
        accession=audit["accession"], ancestry=audit["ancestry"], build=audit["build"],
        snps={"raw_release": audit["input_rows"], "eligible_common": eligible, "unmatched_common": unmatched,
              "candidate": expected["snps"], "primary_input": 0},
        sample_size=audit["sample_size"], candidate=expected,
        maximum_unmatched_fraction=limit, maf_strictly_greater_than=settings["maf_min_exclusive"],
    )
    if (audit["trait"] != trait
            or audit["accession"] != details["accession"] or audit["ancestry"] != details["ancestry"]
            or audit["maf_strictly_greater_than"] != settings["maf_min_exclusive"]
            or audit["max_unmatched_fraction"] != limit
            or eligible <= 0 or matched <= 0 or matched != expected["snps"] or matched + unmatched != eligible
            or audit["unmatched_fraction"] != unmatched / eligible):
        raise ValueError("Common eligibility, matching counts, or approved parameters disagree")
    qc["unmatched_fraction"] = unmatched / eligible
    if audit["status"] != "coverage_below_threshold" or unmatched / eligible > limit:
        raise ValueError("The trait failed common-variant EUR reference coverage")
    qc["minimum_expected_magma_loss_fraction"] = (unmatched + expected["n_below_magma_minimum"]) / eligible
    if qc["minimum_expected_magma_loss_fraction"] > limit:
        raise ValueError("The trait exceeds the SNP-loss limit after MAGMA's minimum-N filter")
    if audit["sample_size"]["fields"] != sample_fields or audit["raw_qc_counts_overlap"]["invalid_n"]:
        raise ValueError("Resolve the release-specific sample-size fields before MAGMA")
    source = Path(snakemake.input.candidate)
    with source.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != expected["sha256"]:
        raise ValueError("Candidate checksum differs from the common-coverage audit")
    destination = Path(snakemake.output.pval)
    temporary = destination.with_suffix(".tmp")
    try:
        shutil.copyfile(source, temporary)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    qc["snps"]["primary_input"] = matched
    qc["sha256"] = digest
    qc["status"] = "input_qc_passed"
    write_json(snakemake.output.qc, qc)
except Exception as error:
    qc["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], qc)

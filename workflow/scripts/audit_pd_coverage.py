"""Run and record the PD-only coverage diagnostic as a Snakemake target."""

import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from seismic_ts2.io import write_json
from seismic_ts2.pd_coverage import audit

inputs = snakemake.input
bim, = (path for path in inputs.reference if path.endswith(".bim"))
synonyms, = (path for path in inputs.reference if path.endswith(".synonyms"))
with Path(inputs.manifest).open(newline="") as handle:
    row, = (row for row in csv.DictReader(handle, delimiter="\t") if row["key"] == "PD_nalls2019")
prep = json.loads(Path(inputs.preparation).read_text())
report = {"trait": row["key"], "accession": row["accession"], "snps": {"input": prep["snps"]["input"]},
          "harmonization": prep["snps"], "coordinate_inputs": {}, "max_loss_fraction": .2,
          "status": "diagnostic_failed", "checksums": {}}
try:
    if (row["genome_build"], row["ancestry"], prep["status"], prep["observed_md5"]) != (
        "GRCh38", "EUR", "prepared", row["md5_expected"]
    ):
        raise ValueError("Unexpected PD accession build, ancestry or preparation provenance")
    for name, path, method, expected in (
        ("gwas", inputs.raw, "md5", row["md5_expected"]),
        ("hg38_to_hg19", inputs.chain_38_to_37, "md5", "ff3031d93792f4cbb86af44055efd903"),
        ("hg19_to_hg38", inputs.chain_37_to_38, "md5", "35887f73fe5e2231656504d1f6430900"),
        ("liftOver", inputs.liftover, "sha256", "f6db0d9006f25f22b88184078526b84d74a846cf88a866282ce10df72b0dd73f"),
    ):
        with Path(path).open("rb") as handle:
            observed = hashlib.file_digest(handle, method).hexdigest()
        report["checksums"][name] = {method: observed}
        if observed != expected:
            raise ValueError(f"{name}: checksum mismatch")
    with TemporaryDirectory(prefix="pd-liftover-", dir="data/gwas") as directory:
        audit(inputs.raw, inputs.prepared, bim, synonyms, Path(inputs.liftover).resolve(),
              inputs.chain_38_to_37, inputs.chain_37_to_38, Path(directory), report)
    if report["snps"]["prepared"] != prep["snps"]["output"]:
        raise ValueError("Prepared SNP count differs from harmonization QC")
    report["status"] = ("blocked" if report["snps"]["loss_fraction"] > report["max_loss_fraction"]
                        else "coverage_requires_review")
    write_json(snakemake.output[0], report)
except Exception as error:
    report["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], report)

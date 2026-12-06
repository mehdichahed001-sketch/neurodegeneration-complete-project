"""Write common-variant diagnostics without modifying any MAGMA inputs."""

import csv
import hashlib
from pathlib import Path

from seismic_ts2.common_coverage import audit
from seismic_ts2.io import write_json

trait = snakemake.wildcards.trait
inputs = snakemake.input
output = snakemake.output
settings = snakemake.config["common_variant_diagnostic"]
details = snakemake.config["traits"][trait]
key = details["input_key"]
with Path(inputs.manifest).open(newline="") as handle:
    manifest = {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")}
report = {"trait": trait, "status": "audit_failed", "checksums": {}}
try:
    manifest_row = manifest[key]
    report.update(accession=manifest_row["accession"], build=manifest_row["genome_build"],
                  ancestry=manifest_row["ancestry"])
    checks = [
        (inputs.raw, "md5", manifest_row["md5_expected"]),
        (inputs.bim, "md5", "48fbc06e2ec736fbcc58989cb1727322"),
        (inputs.genes, "md5", manifest["NCBI37.3_gene_loc"]["md5_expected"]),
    ]
    if inputs.leads:
        checks.append((inputs.leads[0], "sha256",
                       "575219c7939b256d1ce4b450c929840836ddf2cec164c51f41d6e6ec4b3c7c0b"))
    if trait == "PD_nalls2019":
        original_digest = "2da3d2f941b3db912efcd6f9022ff328b4780bd6df86924f5bdfffcef91e20cb"
        prepared_digest = "1b101fcf5d495bb59c38c55081aef14ca8fe3b3b3c47fb521f6fa59a036579e2"
        checks.append((inputs.original_pd_audit[0], "sha256", original_digest))
        for name, digest in (("PD_nalls2019.pval", prepared_digest),
                             ("PD_nalls2019.coverage.json", original_digest)):
            local = Path("data/gwas", name)
            if local.is_file():
                checks.append((local, "sha256", digest))
    for path, algorithm, expected in checks:
        with Path(path).open("rb") as handle:
            digest = hashlib.file_digest(handle, algorithm).hexdigest()
        report["checksums"][Path(path).name] = {algorithm: digest}
        if digest != expected:
            raise ValueError(f"{path} failed the expected {algorithm} check")

    window = [1000 * int(x) for x in snakemake.config["magma"]["window"].split(",")]
    result, genes, loci = audit(inputs.raw, key, details["cohort_size_upper_bound"], inputs.bim, inputs.genes,
                                window, settings["maf_min_exclusive"], settings["max_unmatched_fraction"],
                                inputs.leads[0] if inputs.leads else None, output.candidate,
                                snakemake.config["magma"]["p_floor"])
    report.update(result)
    with Path(output.candidate).open("rb") as handle:
        report["magma_candidate"]["sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
    genes.to_csv(output.genes, index=False, sep="\t")
    if loci is not None:
        loci.to_csv(output.loci, index=False, sep="\t")
    else:
        Path(output.loci).write_text("rsid\trows_in_release\tcommon_eligible\tcommon_exact\tpublic_p_lt_5e_8\n")
    write_json(output.qc, report)
except Exception as error:
    report["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], report)

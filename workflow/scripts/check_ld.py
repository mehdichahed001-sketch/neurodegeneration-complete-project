"""Record preflight LD coverage using the EUR BIM and its bundled aliases."""

import json
from pathlib import Path

from seismic_ts2.gwas import ld_coverage
from seismic_ts2.io import write_json

inputs = snakemake.input
bim, = (path for path in inputs.reference if path.endswith(".bim"))
synonyms, = (path for path in inputs.reference if path.endswith(".synonyms"))
preparation = json.loads(Path(inputs.qc).read_text())
report = {"trait": snakemake.wildcards.trait, "status": "blocked"}
try:
    counts = ld_coverage(inputs.pval, bim, synonyms)
    input_snps = preparation["snps"]["input"]
    possible_matches = counts["direct"] + counts["synonym_candidates"]
    counts.update(input=input_snps, possible_matches=possible_matches,
                  total_loss_lower_bound=1 - possible_matches / input_snps)
    report["snps"] = counts
    if preparation["status"] != "prepared" or counts["prepared"] != preparation["snps"]["output"]:
        raise ValueError("MAGMA table and harmonization QC disagree")
    if counts["total_loss_lower_bound"] > .2:
        raise ValueError("GWAS SNP loss exceeds 20% even after allowing LD synonym candidates")
    report["status"] = "preflight_passed"
except Exception as error:
    report["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], report)

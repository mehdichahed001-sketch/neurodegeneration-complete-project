"""Run and validate the one-sided mean-expression-conditioned MAGMA complement."""

import hashlib
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
prefix = str(Path(o.raw).with_suffix("").with_suffix(""))
console = Path(snakemake.log[0]).with_suffix(".out")
console.parent.mkdir(parents=True, exist_ok=True)
qc = {"status": "blocked"}
try:
    with Path(i.binary).open("rb") as handle:
        digest = hashlib.file_digest(handle, "md5").hexdigest()
    if digest != "cd606493fbdce8c6c9e7374725b7d72d":
        raise ValueError("Unverified MAGMA v1.10 executable")
    args = [i.binary, "--gene-results", i.genes_raw, "--gene-covar", i.covar,
            "--model", "direction-covar=greater", "condition-hide=mean_log_expr", "--out", prefix]
    with console.open("w") as output:
        subprocess.run(args, check=True, stdout=output, stderr=subprocess.STDOUT)
    raw = pd.read_csv(o.raw, sep=r"\s+", comment="#")
    mapping = pd.read_csv(i.labels, sep="\t")
    if raw.VARIABLE.duplicated().any() or set(raw.VARIABLE) != set(mapping.VARIABLE):
        raise ValueError("MAGMA output does not cover precisely the declared cell types")
    expected = sum(1 for _ in Path(i.covar).open()) - 1
    if not raw.NGENES.eq(expected).all() or not np.isfinite(raw.P).all() or not raw.P.between(0, 1).all():
        raise ValueError("MAGMA gene-property counts or statistics disagree with the verified model inputs")
    table = mapping.merge(raw, on="VARIABLE", validate="one_to_one")
    table["fdr"] = false_discovery_control(table.P)
    table.assign(trait=snakemake.wildcards.trait).sort_values("P").to_csv(o.table, sep="\t", index=False)
    qc.update(status="gene_property_complete", genes=expected, groups=len(table), binary_md5=digest,
              model=["direction-covar=greater", "condition-hide=mean_log_expr"])
except Exception as error:
    qc["error"] = str(error)
    raise
finally:
    write_json(snakemake.log[0], qc)

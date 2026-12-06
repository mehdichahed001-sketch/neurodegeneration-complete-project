"""Verify the vectorized slope, p-values and DFBETAS on the primary fits."""

import numpy as np
import pandas as pd

from seismic_ts2.io import write_json
from seismic_ts2.ols import ols

specificity = pd.read_csv(snakemake.input.specificity, sep="\t", dtype={"entrez": str},
                          float_precision="round_trip").set_index("entrez")
reports = []
passed = True
for trait, magma, package, influence in zip(snakemake.params.traits, snakemake.input.magma,
                                             snakemake.input.track_a, snakemake.input.influence, strict=True):
    z = pd.read_csv(magma, sep=r"\s+", dtype={"GENE": str}).set_index("GENE").loc[specificity.index, "ZSTAT"]
    a = pd.read_csv(package, sep="\t", float_precision="round_trip").set_index("cell_type").loc[specificity.columns]
    fit = ols(z, specificity, influence=True)
    bdelta = float(np.max(np.abs(fit.beta - a.beta)))
    pdelta = float(np.max(np.abs(fit.p - a.p)))
    inf = pd.read_csv(influence, sep="\t", dtype={"gene": str}, float_precision="round_trip")
    ddelta = 0.0
    flags_equal = True
    for name, rows in inf.groupby("cell_type"):
        values = fit.dfbetas[:, specificity.columns.get_loc(name)]
        ordered = rows.set_index("gene").loc[specificity.index]
        ddelta = max(ddelta, float(np.max(np.abs(values - ordered.dfbetas))))
        flags_equal &= bool(np.array_equal(values > 2 / np.sqrt(len(z)), ordered.is_influential))
    ok = bdelta < 1e-10 and pdelta < 1e-10 and ddelta < 1e-10 and flags_equal
    passed &= ok
    reports.append({"trait": trait, "genes": len(z), "groups": len(a), "max_beta_delta": bdelta,
                    "max_p_delta": pdelta, "max_dfbetas_delta": ddelta, "flags_equal": flags_equal, "passed": ok})
qc = {"passed": passed, "traits": reports}
write_json(snakemake.log[0], qc)
if not passed:
    raise ValueError("Track B differs from production Track A")
write_json(snakemake.output[0], qc)

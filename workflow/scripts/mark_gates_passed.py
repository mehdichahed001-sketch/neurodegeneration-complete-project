"""Publish the enrichment gate stamp only after successful G1 and G2."""

import json
from pathlib import Path

from seismic_ts2.io import write_json

g1 = json.loads(Path(snakemake.input.g1).read_text())
g2 = json.loads(Path(snakemake.input.g2).read_text())
passed = (g1.get("passed") is True and g2.get("passed") is True
          and len(g2.get("controls", [])) == 2
          and all(control.get("passed") is True for control in g2["controls"]))
write_json(snakemake.log[0], {"passed": passed, "controls": len(g2.get("controls", []))})
if not passed:
    raise ValueError("Production G1 or G2 failed; review results/qc/gates_report.md")
Path(snakemake.output[0]).write_text("G1 and G2 passed\n")

"""Render the Snakemake rule graph without executing nested jobs."""

import subprocess

from seismic_ts2.io import write_json

graph = subprocess.check_output(["snakemake", "--nolock", "--rulegraph", "--", "all"])
subprocess.run(["dot", "-Gdpi=150", "-Gfontname=DejaVu Sans",
                "-Nfontname=DejaVu Sans", "-Efontname=DejaVu Sans",
                "-Tpng", "-o", snakemake.output[0]], input=graph, check=True)
write_json(snakemake.log[0], {"dot_lines": len(graph.splitlines()), "figures": 1})

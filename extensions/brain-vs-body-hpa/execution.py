"""Snakemake entry points for central–peripheral workflow steps."""
import json
from pathlib import Path
import subprocess
from time import monotonic

import analysis as a

job = snakemake
cfg = job.config
action = job.params.action
start = monotonic()
for key in [*job.output, *job.log]:
    Path(key).parent.mkdir(parents=True, exist_ok=True)

if action == "verify":
    qc = a.verify(cfg)
elif action == "provenance":
    qc = a.schizophrenia_provenance()
elif action == "tests":
    with Path(job.log[0]).open("w") as stream:
        check = subprocess.run(["python", "-m", "pytest", "-q", str(a.DIR / "test_analysis.py")],
                               stdout=stream, stderr=subprocess.STDOUT)
    qc = {"passed": check.returncode == 0, "exit_code": check.returncode, "test_log": str(job.log[0])}
elif action == "prepare":
    qc = a.prepare(job.wildcards.atlas, cfg, job.output)
elif action == "markers":
    table, qc = a.markers(cfg)
    a.write(table, job.output.table)
elif action == "controls":
    table, qc = a.controls(job.wildcards.atlas, job.input.primary, job.input.labels, cfg)
    a.write(table, job.output.table)
elif action == "smoke":
    qc = a.smoke(cfg)
elif action == "baseline":
    qc = a.baseline(cfg)
elif action == "fit":
    table, qc = a.fit(job.wildcards.endpoint, job.wildcards.atlas, job.wildcards.predictor, job.input, cfg)
    a.write(table, job.output.table)
elif action == "report":
    from reporting import report
    qc = report(job.input, job.output, cfg)
else:
    raise ValueError(f"Unknown workflow action {action}")

Path(job.output.qc).write_text(json.dumps({**qc, "wall_seconds": round(monotonic() - start, 3)},
                                         indent=2, sort_keys=True) + "\n")

"""Record the model's configuration, manifest digest and code revision."""

from datetime import datetime, timezone
import hashlib
from pathlib import Path
import subprocess

from seismic_ts2.io import write_json

provenance = {
    "config_sha256": hashlib.sha256(Path(snakemake.input.config).read_bytes()).hexdigest(),
    "inputs_digest": hashlib.sha256(Path(snakemake.input.manifest).read_bytes()).hexdigest(),
    "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
    "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
}
write_json(snakemake.output[0], provenance)
write_json(snakemake.log[0], provenance)

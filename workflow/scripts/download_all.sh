#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
python3 - "$@" <<'PY'
import csv
import fcntl
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path


def download(partial, row, result):
    """Resume at the current file length on each independent curl attempt."""
    attempts = result["attempts"] = []
    expected_size = int(row["bytes"]) if row["bytes"] else None
    for attempt in range(4):
        start = partial.stat().st_size if partial.exists() else 0
        if expected_size is not None and start >= expected_size:
            return
        transfer = subprocess.run([
            "curl", "--fail", "--location", "--silent", "--show-error",
            "--user-agent", "TS2-Enrichment-Research/1.0 (research input verification)",
            "--connect-timeout", "20", "--speed-limit", "1", "--speed-time", "60",
            "--continue-at", "-", "--output", str(partial), row["source_url"],
        ])
        end = partial.stat().st_size if partial.exists() else 0
        attempts.append({"start_bytes": start, "end_bytes": end, "curl_exit": transfer.returncode})
        if end < start:
            raise ValueError(f"{row['key']}: partial file shrank from {start} to {end} bytes")
        if transfer.returncode == 0:
            return
        if attempt < 3:
            time.sleep(2**attempt)
    transfer.check_returncode()

directories = {
    "atlas": "data/raw/atlas",
    "gwas": "data/raw/gwas",
    "mapping": "ref",
    "reference": "ref",
    "zenodo": "data/raw/zenodo",
}
with Path("config/inputs.tsv").open(newline="") as handle:
    manifest = {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")}

keys = sys.argv[1:] or list(manifest)
unknown = set(keys) - manifest.keys()
if unknown:
    sys.exit("Unknown input keys: " + ", ".join(sorted(unknown)))

qc_path = Path(os.environ.get("TS2_DOWNLOAD_QC", "logs/download_all.qc.json"))
qc_path.parent.mkdir(exist_ok=True)
qc = {"files_requested": len(keys), "files_verified": 0, "files": []}
try:
    for key in keys:
        row = manifest[key]
        expected = row["md5_expected"]
        if row["access"] != "open" or not re.fullmatch(r"[0-9a-f]{32}", expected):
            raise ValueError(f"{key}: requires an open input and an expected MD5")

        filename = row["filename"]
        if Path(filename).name != filename or filename in ("", ".", ".."):
            raise ValueError(f"{key}: invalid manifest filename")
        destination = Path(directories[row["kind"]], filename)
        destination.parent.mkdir(parents=True, exist_ok=True)
        partial = destination.with_name(filename + ".part")
        result = {"key": key, "path": str(destination), "status": "pending"}
        qc["files"].append(result)
        try:
            with partial.with_suffix(".part.lock").open("a") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                output = destination if destination.exists() else partial
                if output == partial:
                    download(partial, row, result)
                with output.open("rb") as handle:
                    result["md5"] = hashlib.file_digest(handle, "md5").hexdigest()
                result["bytes"] = output.stat().st_size
                if result["md5"] != expected or (
                    row["bytes"] and result["bytes"] != int(row["bytes"])
                ):
                    raise ValueError(f"{key}: size or MD5 mismatch for {output}")
                if output == partial:
                    partial.rename(destination)
            result["status"] = "verified"
            result["utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
            qc["files_verified"] += 1
            print(f"Verified {key} ({result['bytes']} bytes)", flush=True)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            result["status"] = "failed"
            result["error"] = str(error)
            result["partial_bytes"] = partial.stat().st_size if partial.exists() else 0
            print(result["error"], file=sys.stderr, flush=True)
finally:
    qc_path.write_text(json.dumps(qc, indent=2) + "\n")
if qc["files_verified"] != qc["files_requested"]:
    sys.exit(1)
PY

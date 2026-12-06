#!/usr/bin/env python3
"""Resume the public atlas and GWAS transfers with bounded concurrency."""

import argparse
import csv
import fcntl
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIRECTORIES = {"atlas": "data/raw/atlas", "gwas": "data/raw/gwas"}
QUEUE_LOCK = "logs/resume_open_inputs.lock"


def download(row, restart_invalid):
    key = row["key"]
    command = ["bash", "workflow/scripts/download_all.sh"]
    if restart_invalid:
        command.append("--restart-invalid")
    env = dict(os.environ, TS2_DOWNLOAD_QC=f"logs/download_{key}.qc.json")
    with open(f"logs/download_{key}.out", "a") as log:
        return subprocess.call([*command, key], env=env, stdout=log, stderr=log)


def priority(row):
    path = Path(DIRECTORIES[row["kind"]], row["filename"])
    partial = path.with_name(path.name + ".part")
    return not path.exists(), not partial.exists(), int(row["bytes"] or 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--restart-invalid", action="store_true")
    parser.add_argument("--atlas-jobs", type=int, default=5)
    parser.add_argument("--gwas-jobs", type=int, default=4)
    parser.add_argument("keys", nargs="*")
    args = parser.parse_args()
    if args.restart_invalid and not args.keys:
        parser.error("--restart-invalid requires explicit input keys")
    if min(args.atlas_jobs, args.gwas_jobs) < 1:
        parser.error("job limits must be positive")

    os.chdir(ROOT)
    with open("config/inputs.tsv", newline="") as handle:
        rows = {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")
                if row["kind"] in DIRECTORIES and row["access"] == "open"}
    unknown = set(args.keys) - rows.keys()
    if unknown:
        parser.error(f"unknown public atlas or GWAS keys: {', '.join(sorted(unknown))}")
    selected = [rows[key] for key in dict.fromkeys(args.keys or rows)]

    Path(QUEUE_LOCK).parent.mkdir(exist_ok=True)
    with open(QUEUE_LOCK, "a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.exit(1, "An acquisition queue is already running in this repository.\n")
        outcomes = {}
        with ThreadPoolExecutor(args.atlas_jobs) as atlases, ThreadPoolExecutor(args.gwas_jobs) as gwas:
            pools = {"atlas": atlases, "gwas": gwas}
            jobs = {pools[row["kind"]].submit(download, row, args.restart_invalid): row["key"]
                    for row in sorted(selected, key=priority)}
            for job in as_completed(jobs):
                key = jobs[job]
                status = job.result()
                outcomes[key] = status
                print(f"{key}: download helper exit {status}", flush=True)
        verified = sum(status == 0 for status in outcomes.values())
        qc = {"files_requested": len(selected), "files_verified": verified, "exit_status_by_key": outcomes}
        Path("logs/resume_open_inputs.qc.json").write_text(json.dumps(qc, indent=2) + "\n")
        return int(verified != len(selected))


if __name__ == "__main__":
    raise SystemExit(main())

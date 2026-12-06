#!/usr/bin/env python3
"""Run Snakemake preflight once each independent input set is present."""

import argparse
import csv
import fcntl
import json
import os
import subprocess
import time
from pathlib import Path

from resume_open_inputs import QUEUE_LOCK, ROOT

TRAITS = {
    "AD_bellenguez2022": "AD_bellenguez2022",
    "PD_nalls2019": "PD_nalls2019",
    "ALS_vanrheenen2021_EUR": "ALS_vanrheenen2021_EUR_original",
}


def queue_running():
    try:
        with open(QUEUE_LOCK) as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        return True
    except FileNotFoundError:
        pass
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wait", action="store_true", help="wait while the acquisition queue holds its lock")
    parser.add_argument("--cores", type=int, default=6)
    parser.add_argument("--mem-mb", type=int, default=20000)
    parser.add_argument("--use-conda", action="store_true")
    parser.add_argument("--skip-trait", action="append", choices=TRAITS, default=[],
                        help="leave a trait on hold while validating other inputs")
    parser.add_argument("--audit-pd-coverage", action="store_true",
                        help="schedule the PD coverage diagnostic without issuing its LD preflight stamp")
    args = parser.parse_args()

    os.chdir(ROOT)
    with open("config/inputs.tsv", newline="") as handle:
        rows = {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")}
    pending = {f"data/gwas/{trait}.ld_checked.flag": [Path("data/raw/gwas", rows[key]["filename"])]
               for trait, key in TRAITS.items() if trait not in args.skip_trait}
    if args.audit_pd_coverage:
        pending["data/gwas/PD_nalls2019.coverage.json"] = [
            Path("data/raw/gwas", rows["PD_nalls2019"]["filename"]),
            *(Path("ref/pd-coordinate-audit", name) for name in (
                "hg38ToHg19.over.chain.gz", "hg19ToHg38.over.chain.gz", "lift-env/bin/liftOver"
            )),
        ]
    pending["results/qc/g1_passed.json"] = [Path("data/raw/atlas", row["filename"])
                                           for row in rows.values() if row["kind"] == "atlas"]
    command = ["snakemake", "--rerun-incomplete", "--cores", str(args.cores), "--resources",
               f"mem_mb={args.mem_mb}"]
    if args.use_conda:
        command.append("--use-conda")
    outcomes = {}
    requested = len(pending)
    lock_path = Path("logs/validate_completed_inputs.lock")
    lock_path.parent.mkdir(exist_ok=True)
    with lock_path.open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.exit(1, "A validation watcher is already running in this repository.\n")
        while pending:
            # Read the queue state first so an exiting queue cannot hide its last promotion.
            active = args.wait and queue_running()
            for target, files in list(pending.items()):
                if all(path.is_file() for path in files):
                    print(f"Checking {target}", flush=True)
                    result = subprocess.call([*command, "--", target], pass_fds=(lock.fileno(),))
                    outcomes[target] = result
                    print(f"{target}: Snakemake exit {result}", flush=True)
                    del pending[target]
            if not pending or not active:
                break
            time.sleep(30)
        qc = {"targets_requested": requested, "targets_checked": len(outcomes),
              "exit_status_by_target": outcomes, "pending": list(pending),
              "held_traits": args.skip_trait}
        Path("logs/validate_completed_inputs.qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    if pending:
        print("Waiting for complete inputs for " + ", ".join(pending), flush=True)
    return int(bool(pending) or any(outcomes.values()))


if __name__ == "__main__":
    raise SystemExit(main())

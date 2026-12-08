"""Snakemake entry point recording per-job gates and scoped holds."""
import subprocess
import sys
from pathlib import Path

import pandas as pd

import common
import conditional
import donor
import ld_blocks
from seismic_ts2.io import write_json

i, o = snakemake.input, snakemake.output
cfg = snakemake.config
action = snakemake.params.action
trait = getattr(snakemake.wildcards, "trait", None)


def gate(call, *args):
    try:
        return call(*args)
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
        return {"passed": False, "error": str(error), "type": type(error).__name__}


def work():
    if action == "verify":
        report = common.verify(cfg)
    elif action == "unit":
        path = str(Path(snakemake.log[0]).with_suffix(".out"))
        with open(path, "w") as console:
            subprocess.run([sys.executable, "-m", "pytest", "-q", str(i.tests), "-k", snakemake.params.expression], check=True,
                           stdout=console, stderr=subprocess.STDOUT)
        report = {"passed": True, "suite": str(i.tests), "selection": snakemake.params.expression, "console": path}
    elif action == "ld_gate":
        report = gate(ld_blocks.validation, trait, cfg)
    elif action == "ld_fit":
        report = common.load(i.gate)
        if report["passed"]:
            table, membership, report = ld_blocks.influence(trait, cfg)
            report["passed"] = True
        else:
            table = pd.DataFrame(columns=["trait", "cell_type", "absolute_rank", "standardized_change", "flagged"])
            membership = pd.DataFrame(columns=["entrez", "block"])
            report = {"passed": False, "reason": "LD_baseline_or_refit_gate", "deletions": 0}
        table.to_parquet(o.table, index=False)
        common.write_table(membership, o.membership)
        write_json(o.status, {"trait": trait, **report})
        return report
    elif action == "magma_smoke":
        report = gate(conditional.smoke)
    elif action == "magma_baseline":
        smoke = common.load(i.smoke)
        report = (gate(conditional.baseline_gate, trait, cfg) if smoke["passed"]
                  else {"passed": False, "reason": "MAGMA_synthetic_gate"})
    elif action == "magma_fit":
        table, report = conditional.run_endpoint(trait, cfg, common.load(i.baseline), common.load(i.smoke))
        common.write_table(table, o.table)
        return report
    elif action == "magma_collect":
        table, report = conditional.collect(i.tables, cfg)
        common.write_table(table, o.table)
        write_json(o.status, report)
        return report
    elif action == "donor_atlas":
        report = gate(donor.cube_check, cfg, o)
        if not report["passed"]:
            pd.DataFrame().to_parquet(o.matrix)
            common.write_table(pd.DataFrame(columns=["cell_type"]), o.groups)
            common.write_table(pd.DataFrame(columns=["cell_type", "donor"]), o.pairs)
        write_json(o.status, report)
        return report
    elif action == "donor_controls":
        atlas = common.load(i.atlas)
        if atlas["passed"]:
            matrix = pd.read_parquet(i.matrix)
            groups = common.tsv(i.groups)
            try:
                table, report = donor.controls(matrix, groups, cfg)
            except (ValueError, KeyError) as error:
                table, report = pd.DataFrame(columns=["trait", "cell_type", "p", "q"]), {
                    "passed": False, "reason": str(error), "tests": 0, "controls": []}
        else:
            table, report = pd.DataFrame(columns=["trait", "cell_type", "p", "q"]), {
                "passed": False, "reason": "donor_atlas_equivalence", "tests": 0, "controls": []}
        common.write_table(table, o.table)
        write_json(o.status, report)
        return report
    elif action == "donor_fit":
        controls = common.load(i.controls)
        if controls["passed"]:
            matrix = pd.read_parquet(i.matrix)
            groups = common.tsv(i.groups)
            x, scores, frozen = common.aligned(trait, cfg)
            balanced = matrix.loc[x.index]
            common.require(balanced.columns.equals(x.columns), "Donor association changed the frozen cell axis")
            table = donor.family(balanced, scores.ZSTAT, groups, cfg).assign(trait=trait,
                frozen_beta=frozen.beta.to_numpy(), frozen_p=frozen.p.to_numpy(), frozen_q=frozen.fdr.to_numpy())
            report = {"passed": True, "genes": len(balanced), "tests": len(table),
                      "estimated": int(table.p.notna().sum()), "hits": int(table.q.lt(cfg["shared"]["alpha"]).sum())}
        else:
            table = pd.DataFrame(columns=["trait", "cell_type", "beta", "se", "p", "q", "status"])
            report = {"passed": False, "reason": "donor_balanced_control_gate", "tests": 0}
        common.write_table(table, o.table)
        write_json(o.status, {"trait": trait, **report})
        return report
    elif action == "report":
        from publication import publish
        return publish(i, o, cfg)
    else:
        raise ValueError(f"Unknown enhancement job: {action}")
    write_json(o[0], {"trait": trait, **report} if trait else report)
    return report


log = Path(snakemake.log[0])
log.parent.mkdir(parents=True, exist_ok=True)
try:
    for output in o:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
    outcome = work()
except Exception as error:
    write_json(log, {"action": action, "trait": trait, "passed": False, "error": str(error)})
    raise
write_json(log, {"action": action, "trait": trait, **outcome})

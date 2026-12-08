"""Read frozen analysis assets and enforce common enhancement contracts."""
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import yaml
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from seismic_ts2.ols import ols
from seismic_ts2.commit_ids import remap_commit

DESIGN = Path("exploratory/scientific-enhancement")
DATA = Path("data/scientific-enhancement")
OUT = Path("results/scientific-enhancement")
LOG = Path("logs/scientific-enhancement")
EXT = ("lbd", "ftd", "hd")
REFS = {"anchor": "refs/heads/master", "extension": "refs/tags/extension-fc3de24^{}",
        "audit": "refs/heads/audit/extension-fc3de24"}
NGENES = {"lbd": 14891, "ftd": 14915, "hd": 14891}
EPS = 1e-10


def require(valid, message):
    if not valid:
        raise ValueError(message)


def sha(path, algorithm="sha256"):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def tsv(path, **kwargs):
    return pd.read_csv(path, sep="\t", float_precision="round_trip", **kwargs)


def write_table(table, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", index=False, na_rep="NA")


def endpoint(trait):
    if trait in EXT:
        d = f"data/gwas-extension/{trait}"
        return dict(spec=f"{d}/specificity/primary.tsv", genes=f"{d}/magma.genes.out",
                    raw=f"{d}/magma.genes.raw", covar=f"{d}/gp_covar.tsv", labels=f"{d}/gp_labels.tsv",
                    gp=f"results/gwas-extension/{trait}.gp.tsv", table="results/gwas-extension/primary.tsv")
    return dict(spec="data/spec/primary.disease.tsv", genes=f"data/magma/{trait}.genes.out",
                raw=f"data/magma/{trait}.genes.raw", covar="data/gp/primary.tsv",
                labels="data/gp/cell_type_labels.tsv", gp=f"results/gp/{trait}.tsv",
                table="results/associations.tsv.gz")


def unique(frame, keys):
    require(not frame[keys].isna().any().any() and not frame.duplicated(keys).any(), f"Invalid keys: {keys}")
    return frame.set_index(keys)


def spec(path):
    frame = unique(tsv(path, dtype={"entrez": str}), ["entrez"])
    require(np.isfinite(frame).all().all(), f"Nonfinite specificity: {path}")
    return frame


def read_scores(path):
    return unique(pd.read_csv(path, sep=r"\s+", dtype={"GENE": str}), ["GENE"])


def aligned(trait, cfg):
    paths = endpoint(trait)
    x = spec(paths["spec"])
    kept = tsv("data/spec/primary.groups.tsv")
    require(list(x.columns) == list(kept.group) and len(kept) == cfg["shared"]["planned_cell_types"]
            and len(x) == NGENES.get(trait, 14857), f"Frozen atlas axes differ for {trait}")
    z = read_scores(paths["genes"]).loc[x.index]
    require(z.CHR.between(1, 22).all() and np.isfinite(z.ZSTAT).all(), f"Invalid gene scores: {trait}")
    a = tsv(paths["table"])
    a = unique(a.loc[a.trait.eq(trait) & a.label.eq("primary")], ["cell_type"]).loc[x.columns]
    require(a.n_genes.eq(len(x)).all(), f"Frozen gene count differs for {trait}")
    return x, z, a


def baseline(x, z, saved):
    model = ols(z, x)
    deltas = {metric: float(np.max(np.abs(getattr(model, metric) - saved[metric].to_numpy())))
              for metric in ("beta", "se", "p")}
    require(max(deltas.values()) <= EPS, f"Frozen seismic baseline differs: {deltas}")
    return deltas


def adjust(p, fill=1.0):
    p = np.asarray(p, dtype=float)
    present = np.isfinite(p)
    require(((p[present] >= 0) & (p[present] <= 1)).all(), "Invalid p-values")
    q = false_discovery_control(np.where(present, p, fill))
    q[~present] = np.nan
    return q


def verify(cfg):
    require(cfg == yaml.safe_load((DESIGN / "models.yaml").read_text()), "Runtime configuration differs from frozen YAML")
    pin = subprocess.check_output(["git", "rev-parse", "refs/tags/scientific-enhancement-design-v1^{}"], text=True).strip()
    require(pin.startswith("f31ce92"), "Design ref changed")
    for name in ("PROTOCOL.md", "models.yaml", "inputs.sha256", "cube-manifest.sha256"):
        path = DESIGN / name
        require(path.read_bytes() == subprocess.check_output(["git", "show", f"{pin}:{path}"]),
                f"Frozen design changed: {path}")
    for name, ref in REFS.items():
        got = subprocess.check_output(["git", "rev-parse", ref], text=True).strip()
        require(got == remap_commit(cfg["release_refs"][name]), f"Release ref changed: {ref}")
    ledgers = [DESIGN / "inputs.sha256", DESIGN / "cube-manifest.sha256",
               Path("results/gwas-extension/checksums.sha256")]
    counts = {}
    for ledger in ledgers:
        entries = [line.split(maxsplit=1) for line in ledger.read_text().splitlines()]
        for digest, path in entries:
            require(sha(path) == digest, f"Frozen checksum differs: {path}")
        counts[str(ledger)] = len(entries)
    require(Path("results/qc/gates_passed.flag").read_text().strip() == "G1 and G2 passed", "G1/G2 stamp failed")
    for key in ("g1_passed", "g2_controls", "gene_loss_passed", "track_b_equivalence"):
        require(load(f"results/qc/{key}.json")["passed"] is True, f"Anchor gate failed: {key}")
    gene_limit, snp_limit = (cfg["shared"][name] for name in ("max_technical_gene_loss", "max_technical_snp_loss"))
    stages = tsv("results/qc/gene_loss_denominators.tsv")
    require(stages.passed.all() and stages.loss_fraction.le(gene_limit).all(), "Anchor gene losses")
    snps = tsv("results/qc/independent_magma.tsv")
    require(len(snps) == 3 and snps.loss_fraction.le(snp_limit).all(), "Anchor SNP losses")
    admission = load("exploratory/gwas-extension/admission_manifest.json")
    require(set(admission["eligible_endpoints"]) == set(EXT), "Extension admission differs")
    mapping = "data/gwas-extension/atlas/full_map.tsv"
    mapping_digest = sha(mapping)
    require(mapping_digest == admission["analysis_assets_sha256"][mapping], "Frozen atlas crosswalk changed")
    for trait in EXT:
        gate = load(f"data/gwas-extension/{trait}/gene_gate.json")
        require(gate["status"] == "passed" and gate["legacy_primary_check"]["passed"]
                and all(s["passed"] and s["loss_fraction"] <= gene_limit for s in gate["variants"]),
                f"Extension gene loss: {trait}")
        q = load(f"logs/gwas-extension/{trait}.magma.qc.json")
        require(q["status"] == "gene_analysis_complete" and q["total_loss_fraction"] <= snp_limit
                and admission["endpoints"][trait]["status"] == "input_qc_passed", f"Extension SNP loss: {trait}")
        require(load(f"data/gwas-extension/{trait}/equivalence.json")["passed"], f"Track A–B failure: {trait}")
    for trait in cfg["endpoints"]:
        aligned(trait, cfg)
    code = {str(p): sha(p) for p in sorted(DESIGN.glob("*.py"))}
    code.update({str(p): sha(p) for p in [DESIGN / "Snakefile", Path("src/seismic_ts2/ols.py"),
                                          Path("src/seismic_ts2/specificity.py")]})
    return {"passed": True, "design_commit": pin, "release_refs": cfg["release_refs"],
            "implementation_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
            "utc": datetime.now(timezone.utc).isoformat(), "verified_files_by_ledger": counts,
            "input_ledgers": {str(p): sha(p) for p in ledgers}, "models_sha256": sha(DESIGN / "models.yaml"),
            "atlas_crosswalk_sha256": mapping_digest,
            "code_sha256": code, "software": {name: version(name) for name in
                ("numpy", "scipy", "pandas", "pyarrow", "zarr", "snakemake", "matplotlib")},
            "magma_md5": sha("ref/bin/magma", "md5")}

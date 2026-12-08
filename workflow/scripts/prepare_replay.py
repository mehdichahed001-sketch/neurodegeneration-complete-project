"""Expose the study's recorded relative paths in a local Linux/WSL replay directory."""
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
EXTENSIONS = {
    "gwas-extension": "additional-gwas",
    "scientific-enhancement": "donor-balance-and-ld-blocks",
    "central-peripheral": "brain-vs-body-hpa",
    "ad-myeloid-plasma": "plasma-coloc-feasibility",
}


def main():
    work = ROOT / ".replay-work"
    for name in ("data", "ref", "logs"):
        (ROOT / name).mkdir(exist_ok=True)

    def link(name, source):
        destination = work / name
        target = ROOT / source
        destination.parent.mkdir(parents=True, exist_ok=True)
        if destination.is_symlink() and destination.resolve() == target.resolve():
            return
        if destination.exists() or destination.is_symlink():
            raise FileExistsError(f"Existing replay path differs from its source: {destination}")
        destination.symlink_to(target, target_is_directory=target.is_dir())

    for name in ("Snakefile", "config", "src", "workflow", "report", "docs", "envs", "tests",
                 "benchmarks", "data", "ref", "logs", "analysis_plan.md", "AGENTS.md"):
        link(name, name)
    for name in ("qc", "figures", "gp", "influential", "associations.tsv.gz"):
        link(f"results/{name}", f"results/core/{name}")
    for old, new in EXTENSIONS.items():
        link(f"exploratory/{old}", f"extensions/{new}")
        link(f"results/{old}", f"results/extensions/{new}")
    for old, new in {
        "scientific-enhancement-audit": "donor-balance-and-ld-blocks-audit",
        "central-peripheral-audit": "brain-vs-body-hpa-audit",
        "ad-molecular-preflight": "plasma-coloc-preflight",
        "ad-molecular-gates": "plasma-coloc-eligibility",
        "integrated-synthesis": "six-trait-summary",
    }.items():
        link(f"results/{old}", f"results/extensions/{new}")
    link("submission/integrated", "extensions/six-trait-summary")
    for name in ("validation", "archived-extension-audit", "historical-source", "PACKAGE-MANIFEST.sha256"):
        link(name, f"provenance/{name}")
    print(work)


if __name__ == "__main__":
    main()

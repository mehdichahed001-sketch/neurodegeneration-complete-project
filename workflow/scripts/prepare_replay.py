"""Expose the study's recorded relative paths in a local Linux/WSL replay directory."""
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
EXTENSIONS = {
    "gwas-extension": "additional-gwas",
    "scientific-enhancement": "donor-balance-and-ld-blocks",
    "central-peripheral": "brain-vs-body-hpa",
    "ad-myeloid-plasma": "plasma-coloc-feasibility",
}


def main(root=ROOT):
    work = root / ".replay-work"
    for name in ("data", "ref", "logs"):
        (root / name).mkdir(exist_ok=True)

    def link(name, source):
        destination = work / name
        target = root / source
        destination.parent.mkdir(parents=True, exist_ok=True)
        if destination.is_symlink() and destination.resolve() == target.resolve():
            return
        if destination.exists() or destination.is_symlink():
            raise FileExistsError(f"Existing replay path differs from its source: {destination}")
        destination.symlink_to(target, target_is_directory=target.is_dir())

    for name in ("Snakefile", "config", "src", "workflow", "report", "docs", "envs", "tests",
                 "benchmarks", "data", "ref", "logs", "analysis_plan.md", "AGENTS.md"):
        link(name, name)
    # Snakemake unlinks individual outputs before replacing them. Write through
    # this directory link and keep the two historical table names for readers.
    link("results/core", "results/core")
    for name in ("qc", "figures", "gp", "influential", "associations.tsv", "associations.tsv.gz"):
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

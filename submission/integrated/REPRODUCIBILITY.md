# Frozen release replay

Start in the extracted reproducibility archive. The replay uses saved effects and provenance. It reads no raw expression, GWAS or controlled molecular inputs and fits no models. The archive contains the tracked source tree, archived result files required by release checksums, printed MAGMA family outputs, and a Git bundle. Historical release refs and protocols retain their identities.

## Verify the download

Obtain the SHA-256 file with both ZIPs. Run `sha256sum -c integrated-packages.sha256` beside the downloaded archives. Extract one archive at a time into a fresh directory. In each extracted directory, run `sha256sum -c PACKAGE-MANIFEST.sha256`. The manifest covers every other member and verifies the bundled history file as an ordinary archive member.

## Verify and regenerate the manuscript

Use CPython 3.11. The version pins cover direct dependencies. A fresh environment may need package-registry access for installation.

```bash
python3.11 -m venv .replay
source .replay/bin/activate
python -m pip install -r submission/integrated/requirements.txt
python -m snakemake -s submission/integrated/Snakefile --cores 2 --forceall --rerun-incomplete
```

The workflow writes only under `results/integrated-synthesis/` and Snakemake’s own state directory. It extracts independently checkable reporting inputs, audits the numbers, regenerates all vector and raster figures, then renders Markdown and PDF. The human-readable verification result is `results/integrated-synthesis/verification.json`. Numerical rows should reproduce to the published precision. Platform and font library differences can affect figure and PDF bytes. The archived ZIP manifests verify the delivered files before they are regenerated.

For a minimal numerical check with the reporting environment installed, run `python submission/integrated/verify.py` from the archive root. This compares the shipped facts against archived outputs, recomputes the recorded corrections, checks full aggregate-family effects against their printed MAGMA files and validates native release ledgers. Files for the original OLS and MAGMA runs remain in native formats so the original estimation methods and uncertainties remain inspectable. Assertions concern the archived analysis. They do not certify raw-input acquisition or independent cohort replication.

## Inspect full version history

```bash
git bundle list-heads project-history.bundle
git clone --branch submission/integrated-synthesis project-history.bundle project-history
git -C project-history show ad-molecular-audit-0177000
```

`FROZEN-REFS.tsv` records all refs in the bundle as they existed during packaging. The unpacked source tree includes release-restored ignored outputs that Git alone does not provision. Run the reporting replay in the extracted archive root.

## Raw-input workflow

For original raw-input analysis, use the acquisition manifests, `AGENTS.md`, the original `README.md`, and the release-specific protocols listed in the package index. The raw-input workflow has its own pinned environments, hardware requirements and data permissions. Large raw GWAS, cell atlas and genotype/reference files, MAGMA binaries, scripts’ private caches and any controlled molecular data remain at their original sources. A new full raw-input rerun was outside the frozen synthesis and was not performed.

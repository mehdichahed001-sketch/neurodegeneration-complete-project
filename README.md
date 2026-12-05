# seismic × Tabula Sapiens 2.0 × neurodegenerative GWAS

This workflow tests whether MAGMA gene-level association scores for Alzheimer's
disease, Parkinson's disease, and ALS are enriched in Tabula Sapiens 2.0 cell
types. The atlas covers retina and peripheral tissues, with no brain or spinal
cord samples.

## Environment and M0 smoke test

Use Linux or WSL2 with Conda, Git, and curl. The workflow is designed for at
least 150 GB of free disk and 16 GiB RAM with chunking. The recommended setup is
32 GiB RAM and eight or more cores. The WSL2 bootstrap used 23 GiB RAM, six
available CPUs and 954 GiB of free disk.

```bash
conda env create --file envs/py-atlas.yaml
conda env create --file envs/r-seismic.yaml
conda env create --file envs/magma.yaml
conda run -n ts2-r-seismic Rscript -e 'remotes::install_github("ylaboratory/seismic", ref = "1d29b5dea9f51132c246e6587d5eb7f4c2b769c2", dependencies = FALSE, upgrade = "never")'
conda run -n ts2-r-seismic Rscript -e 'testthat::test_file("tests/testthat/test-package-example.R", stop_on_failure = TRUE)'
```

The test runs the four upstream README calls on the bundled mouse FACS and
type 2 diabetes example. It compares the output against
[`package_example.tsv`](results/qc/package_example.tsv). To regenerate the TSV
and the QC counts, run the following from the repository root.

```bash
conda run -n ts2-r-seismic Rscript workflow/scripts/package_example.R \
  results/qc/package_example.tsv logs/package_example.qc.json
```

MAGMA v1.10 is distributed separately by the [CTG lab](https://cncr.nl/research/magma/).
Install the verified static Linux executable into the MAGMA environment.

```bash
conda activate ts2-magma
magma_archive=$(mktemp)
curl -fL --retry 3 -o "$magma_archive" \
  https://raw.githubusercontent.com/cadeleeuw/MAGMA/main/program/magma_v1.10_static.zip
printf '%s  %s\n' e01c9ec24c7dd96d2f95477080bf7ad4 "$magma_archive" | md5sum -c - &&
  unzip -p "$magma_archive" magma > "$CONDA_PREFIX/bin/magma" &&
  printf '%s  %s\n' cd606493fbdce8c6c9e7374725b7d72d "$CONDA_PREFIX/bin/magma" | md5sum -c - &&
  chmod 755 "$CONDA_PREFIX/bin/magma" &&
  magma --version
rm -f "$magma_archive"
conda deactivate
```

## Workflow and data access

The intended full-workflow command is `snakemake --use-conda -j 8`. At M0,
`rule all` is an empty scaffold. The production workflow will use verified
inputs stored outside Git under `data/` and `ref/`. See
[AGENTS.md](AGENTS.md) for the study accessions and [the source inspection](docs/INSPECTION.md)
for the observed package behavior.

## Pre-registered analysis plan

[analysis_plan.md](analysis_plan.md) was frozen in commit `13136cc800a2f834e664566b6a6bc7a252d4e2be` before
disease data processing.

## M2 acquisition checkpoint

The [input manifest](config/inputs.tsv) lists the 28 Figshare tissues, the
selected harmonised GWAS payloads, and reference inputs. Use
`bash workflow/scripts/download_all.sh` from the repository root to fetch
and verify all listed inputs, or pass individual manifest keys as arguments.
The downloader retains partial files for resumption and logs verified bytes
and MD5 values to `logs/download_all.qc.json`.

See [ACCESS_LOG.md](docs/ACCESS_LOG.md) for acquisition status and
[QUESTIONS.md](docs/QUESTIONS.md) for items that need review before advancing.

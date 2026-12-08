# Methods, inputs and reproduction

Start with the [scientific report](../report/report.pdf). For a particular question, use the corresponding record.

| Question | Source |
| --- | --- |
| Where did each dataset come from? | [Access log](ACCESS_LOG.md) and [input manifest](../config/inputs.tsv) |
| Which expression layer, annotations and GWAS fields were used? | [Source inspection](INSPECTION.md) |
| Where did the implementation differ from the published method? | [Method deviations](DEVIATIONS.md) and [gene filtering](GENE_LOSS_AMENDMENT.md) |
| What does the eye microglial label mean? | [Ocular annotation protocol](OCULAR_MICROGLIA_PROTOCOL.md) |

The checkout contains the reports, primary association tables and code. Download the provider inputs for a raw run. Large generated intermediates, expression matrices and reference panels are local. From the repository root run `python3 workflow/scripts/prepare_replay.py` and `cd .replay-work` before following the commands below. The directory maps the published folder names to the paths used by the study scripts. Data downloaded there reside under the repository’s `data/` and `ref/` directories.

Use Linux or WSL2 with Conda, Git, curl, unzip, Graphviz, and Quarto with Typst. Allow at least 150 GB of disk. The verified historical run used six cores and an 18 GB Snakemake memory budget. Raw atlas, GWAS, genotype, and reference files must be staged separately according to the [manifest](../config/inputs.tsv) and [access log](ACCESS_LOG.md).

```bash
conda env create --file envs/py-atlas.yaml
conda env create --file envs/r-seismic.yaml
conda run -n ts2-r-seismic Rscript -e 'remotes::install_github("ylaboratory/seismic", ref = "1d29b5dea9f51132c246e6587d5eb7f4c2b769c2", dependencies = FALSE, upgrade = "never")'
bash workflow/scripts/download_all.sh
```

Install the verified MAGMA v1.10 executable at `ref/bin/magma`; the expected MD5 of the [static archive](https://raw.githubusercontent.com/cadeleeuw/MAGMA/main/program/magma_v1.10_static.zip) is `e01c9ec24c7dd96d2f95477080bf7ad4`, and the extracted executable's MD5 is `cd606493fbdce8c6c9e7374725b7d72d`. The PD coverage audit also requires `PGS000902.txt.gz` in `data/raw/metadata/common_coverage/` with SHA-256 `575219c7939b256d1ce4b450c929840836ddf2cec164c51f41d6e6ec4b3c7c0b`.

```bash
conda activate ts2-r-seismic
seismic_r_bin="$CONDA_PREFIX/bin"
conda activate ts2-py-atlas
export PATH="$CONDA_PREFIX/bin:$seismic_r_bin:$PATH"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export ZARR_ASYNC__CONCURRENCY=4 ZARR_THREADING__MAX_WORKERS=4
snakemake --use-conda --forceall --cores 6 --resources mem_mb=18000 \
  --scheduler greedy -- all verify_inputs
```

The [release verification](../provenance/validation/ab34ac3/RELEASE-VERIFICATION.md) records the completed raw-input replay. The current submission rebuilds the figures and reports from the resulting fits.


## Run the checks

In the study environment, run these commands from `.replay-work/`. The full Python suite uses the original input metadata and intermediate files. These include the donor-specificity matrix and six LD-block Parquet files under [donor balance and LD blocks](../results/extensions/donor-balance-and-ld-blocks/). The R package-example and control checks use the installed seismicGWAS package and the committed fixtures.

```bash
PYTHONPATH=src:exploratory/ad-myeloid-plasma/preflight:exploratory/scientific-enhancement python -m pytest -q tests exploratory
Rscript --vanilla -e 'testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'
```

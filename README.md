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
Install the verified static Linux executable at the reference path used by
the workflow.

```bash
conda activate ts2-magma
mkdir -p ref/bin
magma_stage=$(mktemp -d)
curl -fL --retry 3 -o "$magma_stage/magma.zip" \
  https://raw.githubusercontent.com/cadeleeuw/MAGMA/main/program/magma_v1.10_static.zip
printf '%s  %s\n' e01c9ec24c7dd96d2f95477080bf7ad4 "$magma_stage/magma.zip" | md5sum -c - &&
  unzip -p "$magma_stage/magma.zip" magma > "$magma_stage/magma" &&
  printf '%s  %s\n' cd606493fbdce8c6c9e7374725b7d72d "$magma_stage/magma" | md5sum -c - &&
  install -m 755 "$magma_stage/magma" ref/bin/magma &&
  ref/bin/magma --version
conda deactivate
```

## Workflow and data access

The workflow verifies the Tabula Sapiens inputs, builds tissue-level
statistics and the merged cube, and gates disease models on G1 and G2.
Production G1 requires the 28 verified H5ADs and
their GENCODE and HGNC annotation inputs. The seismic Zenodo archive
remains required for the LDL control in G2. See
[QUESTIONS.md](docs/QUESTIONS.md) for current access issues.

After all atlas inputs are verified and the observed labels have been
recorded in config, put the pinned R environment on `PATH` for its
seismicGWAS installation and run Snakemake with resource limits suitable
for this host. The R rule uses that installed package. Python rules use
the versioned Conda environment.

```bash
conda activate ts2-r-seismic
snakemake --use-conda --cores 6 --resources mem_mb=20000 -- results/qc/g1_passed.json
```

`results/qc/g1_passed.json` records production equivalence. Logs and both
streaming passes' benchmarks are written per rule. See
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

Run `python3 workflow/scripts/resume_open_inputs.py` to queue the public
atlas and GWAS downloads with separate concurrency limits. While that queue
is running, `python3 workflow/scripts/validate_completed_inputs.py --wait`
runs each independent Snakemake preflight as its input files arrive. The
watcher uses the `snakemake` and `Rscript` available on `PATH`. The
downloader locks each file through all retries and passes that lock to curl
so it survives a parent interruption.

Use `--skip-trait PD_nalls2019 --audit-pd-coverage` on the watcher
while the PD LD preflight is on hold. The optional PD target
`data/gwas/PD_nalls2019.coverage.json` audits the selected payload,
including reciprocal assembly and allele checks. It leaves the MAGMA
input and gate stamps untouched. See [INSPECTION.md](docs/INSPECTION.md)
for the pinned chain and executable inputs.

For a known checksum rejection, pass the affected manifest keys to
`resume_open_inputs.py --restart-invalid`. It retains each complete-sized
or oversized partial that fails the publisher MD5 and starts a fresh
transfer. Smaller partials retain their resume offsets.

Use the same downloader to resume M2. To reattempt the blocked archive
individually, run `bash workflow/scripts/download_all.sh seismic_all_data`.
Record verified digests and inspect the available files with the atlas
Python environment.

```bash
PYTHONPATH=src python workflow/scripts/inspect_inputs.py --partial --update-manifest
```

The `verify_inputs` target checks every manifest checksum. Independent
M4 preparation can be requested per trait with
`data/gwas/TRAIT.ld_checked.flag`, replacing `TRAIT` with a disease key
from the config. This verifies the selected GWAS payload, prepares its
SNP, p-value and sample-size columns, verifies and extracts the reference,
and audits possible EUR LD coverage. The target prepares inputs for MAGMA.
Use `data/magma/T2D_bundled.z.tsv` to standardize the packaged T2D scores.

See [ACCESS_LOG.md](docs/ACCESS_LOG.md) for acquisition status and
[QUESTIONS.md](docs/QUESTIONS.md) for items that need review before advancing.

## Common-variant coverage review

The review-only target is `data/gwas/common_coverage/TRAIT.json`,
using a trait key from `config/analysis.yaml` for `TRAIT`. It
produces chromosome and p-value summaries in JSON and per-gene counts
in TSV. It uses the published PD 90-signal score only for the PD target.

```bash
mkdir -p data/raw/metadata/common_coverage
curl -fL --retry 4 \
  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000902/ScoringFiles/PGS000902.txt.gz \
  -o data/raw/metadata/common_coverage/PGS000902.txt.gz
printf '%s  %s\n' 575219c7939b256d1ce4b450c929840836ddf2cec164c51f41d6e6ec4b3c7c0b \
  data/raw/metadata/common_coverage/PGS000902.txt.gz | sha256sum -c -
snakemake --use-conda --cores 2 --resources mem_mb=14000 -- \
  data/gwas/common_coverage/PD_nalls2019.json \
  data/gwas/common_coverage/ALS_vanrheenen2021_EUR.json
```

## Approved primary MAGMA inputs

The dated amendment in [analysis_plan.md](analysis_plan.md) freezes
GWAS-reported MAF > 0.01 and the 20% loss threshold across PD, AD and
European ALS. With MAGMA v1.10 installed and verified at
`ref/bin/magma`, the shared EUR reference annotation and the
trait input gate can be run independently of atlas G1.

```bash
snakemake --use-conda --cores 3 --resources mem_mb=16000 -- \
  data/magma/g1000_35_10.genes.annot \
  data/gwas/PD_nalls2019.primary.pval \
  data/gwas/ALS_vanrheenen2021_EUR.primary.pval
```

The AD target is `data/gwas/AD_bellenguez2022.primary.pval`. It uses
the full checksum-verified release. The `data/magma/TRAIT.genes.out`
target runs independently of the atlas after the verified reference
annotation and the trait's primary input QC. Each run also checks SNP
loss in MAGMA before publishing gene scores. The atlas gene-loss
stop, G1 and G2 govern enrichment.

## Gene attrition and proposed denominators

The [approved amendment](docs/GENE_LOSS_AMENDMENT.md) records verification
of all stage-specific denominators and the original failed audit. The
attrition audit reads the verified atlas cube and writes aggregate
counts for every prespecified specificity variant. The score-overlap
target uses the completed independent MAGMA runs and reports counts only.

```bash
snakemake --use-conda --cores 1 -- results/qc/gene_attrition.tsv
snakemake --use-conda --cores 3 --resources mem_mb=18000 -- results/qc/gene_attrition_score_overlap.tsv
```

## Completed enrichment and report

Install Quarto with its bundled Typst and Graphviz on `PATH`. In the pinned
R environment, the default Snakemake target generates the report, figures,
and all primary and sensitivity association tables.

```bash
snakemake --use-conda -j 8 -- all
```

The [report PDF](report/report.pdf) describes the prespecified tests and
the PD and ALS primary null results, including the model-specific sensitivity
findings. The [compressed association table](results/associations.tsv.gz)
contains the complete results. The workflow generates its uncompressed
counterpart locally. [Donor omission stability](results/qc/lodo_stability.tsv) ·
[MAGMA gene-property tables](results/gp)

Production ran on WSL2 with 23 GiB RAM and six available CPU cores, using the
pinned local environments. The production atlas attrition audit took
13 min 23 s, independent MAGMA took 26 min 52 s, and the final Track A run
including GO took 6 min 22 s. The production fit code is recorded in
`86fa965` for Track A and `3b20e47` for the robustness runs.

A fresh checkout of `88181f0` rebuilt the report tables and rendered the
four-page PDF in 4.1 seconds using the released tables and figures. The
rebuilt table source was byte-identical, and each PDF page had matching
text and embedded figures. This check covered report rendering. A full
clean-checkout replay from raw inputs with `--use-conda` remains unverified.

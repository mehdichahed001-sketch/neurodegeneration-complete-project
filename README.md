# Which cell types carry neurodegenerative disease GWAS signal?

**Project lead: Mehdi CHAHED.**

Of 147 cell types in Tabula Sapiens 2.0, 18 showed enrichment for Alzheimer’s disease (AD). Intermediate monocytes led, followed by macrophages and monocytes. Their shared signal includes *CR1*, *MS4A6A* and *TREM2*. The leading association explained 0.50% of variation in gene-level scores. Parkinson’s disease (PD) and amyotrophic lateral sclerosis (ALS) had zero primary discoveries. The atlas covers peripheral and ocular tissues and lacks brain and spinal cord.

**[Read the five-page report](report/report.pdf)** for the GWAS sources, all 18 AD associations, the influential genes, the tests against the prespecified predictions and the follow-up question.

## How the analysis works

```mermaid
flowchart TD
    A[28 TS2 tissue files] --> B[Cell QC and normalization]
    B --> C[Gene expression specificity for 147 cell types]
    D[European GWAS summary statistics] --> E[MAGMA gene scores]
    C --> F[14,857 shared genes]
    E --> F
    C --> G[Compare specificity with seismicGWAS]
    H[T2D scores from seismicGWAS] --> I[Check pancreatic beta cells and hepatocytes]
    J[LDL scores from Zenodo] --> I
    C --> I
    F --> K[AD, PD and ALS associations]
    G --> K
    I --> K
    K --> L[Donor omissions, locus exclusions and LD-aware models]
    L --> M[Figures and report]
```

| Endpoint | Leading cell type | Within-endpoint BH q | Within-endpoint hits / 147 | Hits after pooling the extension |
| --- | --- | ---: | ---: | ---: |
| Alzheimer’s disease | Intermediate monocyte | 5.03 × 10⁻¹⁶ | 18 | — |
| Parkinson’s disease | Hematopoietic stem cell | 0.455 | 0 | — |
| Amyotrophic lateral sclerosis | Erythroid progenitor cell | 0.0735 | 0 | — |
| Lewy body dementia (post hoc) | Myeloid dendritic cell | 0.0532 | 0 | 0 |
| Sporadic frontotemporal dementia (post hoc) | Hematopoietic stem cell | 0.327 | 0 | 0 |
| Huntington’s disease progression modifier (post hoc) | Type I pneumocyte | 0.0337 | 1 | 0 |

The original three predictions were committed in `adbbca6` before disease processing. The extension protocol defined BH correction within each endpoint as primary and across all 441 extension tests as secondary. No association survived the pooled correction. The HD phenotype measures age at functional decline among expansion carriers. Its leading cell type had pooled q = 0.101 and LD-aware q = 0.585. [Extension protocol](extensions/additional-gwas/PROTOCOL.md) · [Original analysis plan](analysis_plan.md) · [Supporting analyses](extensions/README.md)

![Robustness of the 18 primary AD associations across sensitivity analyses, donor omissions and the LD-aware model](results/core/figures/F6_sensitivity.png)

## Reproduce the work

To rebuild the five-page PDF from a clean checkout, install Quarto with Typst and run `python workflow/scripts/render_report.py`. The saved report tables and PNGs are included. In the association table, influence summaries are populated for the cell types selected for influence analysis. An empty value means the analysis was not run for that row.

**Quick results check.** From the repository root, run the command below with pytest, NumPy, pandas and SciPy installed (all are included in the [study environment](envs/py-atlas.yaml)). It reads the shipped primary-study association table, checks for duplicate tests, and recalculates the Benjamini–Hochberg adjustment within each trait × variant × analysis family. It needs no raw data.

```bash
python -m pytest -q tests/test_results_schema.py
```

The [Snakefile](Snakefile) defines the primary analysis. The [input manifest](config/inputs.tsv) identifies the datasets and the [environment files](envs/) specify package versions. The raw-input workflow uses Linux or WSL2. From the repository root, prepare its recorded paths, then start Snakemake in the study environment.

```bash
python3 workflow/scripts/prepare_replay.py
cd .replay-work
snakemake --use-conda --cores 6 --resources mem_mb=18000 --scheduler greedy -- all verify_inputs
```

[Setup, dependencies and data access](docs/README.md) · [Primary association table](results/core/associations.tsv.gz) · [Influential genes](results/core/influential/genes.tsv) · [Verification and historical runs](provenance/VALIDATION.md) · [Data licensing](licenses/DATA_LICENSING.md)

AI coding agents assisted with implementation, figures and editing under the [project brief](AGENTS.md).

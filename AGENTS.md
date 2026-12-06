# MISSION BRIEF — seismic × Tabula Sapiens 2.0 × neurodegenerative GWAS
Single source of truth for this repository. Re-read it at the start of every session.

---------------------------------------------------------------------------------------------------
## 0. HOW YOU (CODEX) MUST WORK
1. Work strictly milestone by milestone (M0 → M9, section 8). Do not start a milestone until the
   previous milestone's acceptance criteria pass. Commit at the end of each milestone using the
   Git commit policy below.
2. NEVER guess file names, column names, layer names, accession contents or package function
   signatures. Inspect first, write what you found in `docs/INSPECTION.md`, then code against it.
3. Every script logs counts in/out (cells, genes, SNPs, groups) to `logs/<rule>.qc.json`.
   Nothing is dropped silently.
4. STOP conditions. Write the problem in `docs/QUESTIONS.md`, commit, and stop working:
   - a dataset is inaccessible, its content differs from this brief, or network access is blocked
     (in that case also write `workflow/scripts/download_all.sh` with exact commands + checksums
     so the human can run it);
   - a column, layer or label is ambiguous;
   - the equivalence test fails (M3);
   - a positive control fails (M6);
   - the seismicGWAS API differs from what this brief assumes, in a way that changes the analysis;
   - more than 20% of a GWAS's SNPs, or more than 10% of atlas genes, are lost at any step.
5. Record every departure from the published seismic method or from this brief in
   `docs/DEVIATIONS.md`: what changed, why, and its expected effect.
6. FORBIDDEN:
   - fabricating or "illustrating" results;
   - hard-coding expected outcomes;
   - changing any parameter after disease-trait results have been seen;
   - analyzing a subset of the atlas instead of the full atlas;
   - merging atlases into one specificity computation;
   - recomputing UMAPs;
   - committing data files larger than 5 MB;
   - using the cross-ancestry ALS file with the European LD panel;
   - workflow tools other than Snakemake (no ZenML, no Make);
   - any optimizer or metaheuristic (genetic algorithm, PSO, etc.).

### 0.1 Git commit policy

- Use Conventional Commits for every future commit, including milestone completions and stop
  checkpoints. Write the subject as `type(scope): imperative technical description`. Choose a
  type that describes the change and a scope that names the affected component. For example,
  use `fix(atlas): Exclude cells with zero corrected counts`. Never use milestone-only subjects
  such as `M2 checkpoint`. Record milestone identifiers in the body when relevant.
- Keep each commit atomic and meaningful. Include changes that serve one purpose, along with
  their relevant tests and documentation. Commit unrelated changes separately.
- Leave a blank line after the subject and include a body. Describe what was implemented, why
  it was needed, and the scientific rationale where applicable. Record the checks actually
  performed, their scope and outcomes, and any unresolved limitations or pending checks.
  State when validation was not performed. Claim scientific validation or a gate pass only
  when the required checks were run and passed on the required inputs.
- Preserve existing Git history. Apply this policy prospectively and leave existing commits
  and their messages intact.

---------------------------------------------------------------------------------------------------
## 1. CONTEXT
The human is an engineer applying for a research position. Their mentor assigned this task, due
**9 December 2026**:

> Use seismic (Lai, Dannenfelser, Roussarie, Yao, Nature Communications 16:8744, 2025;
> DOI 10.1038/s41467-025-63753-z) on Tabula Sapiens 2.0 to run single-cell enrichment analysis of
> GWAS-derived risk genes for Alzheimer's disease (AD), Parkinson's disease (PD) and ALS. Map
> heritability / risk-gene signal onto cell types.
>
> Deliver a short report covering:
> (1) which GWAS summary statistics were used (source, cohort, accession) and how the risk-gene
>     sets were defined;
> (2) the seismic + TS2 setup (annotations, filtering, QC);
> (3) results and how significance was judged (null model);
> (4) own reading: what is meaningful, what not to trust yet, one concrete follow-up question.
>
> Share the code. Honest reporting matters more than a positive result. If a dataset is not
> accessible, say so instead of working around it silently.

The repository is itself evaluated: it must show a clear, reproducible, efficient data flow.

---------------------------------------------------------------------------------------------------
## 2. SCIENTIFIC BACKGROUND (understand it before coding)

### 2.1 The inference chain
GWAS summary statistics → MAGMA gene-level z-scores (one z per gene).
scRNA-seq atlas → seismic gene × cell-type specificity scores.
Per cell type c, seismic regresses the gene z-scores on the gene specificities.
A positive slope means the trait's risk genes are specifically expressed in c.

### 2.2 seismic, as described in the paper
**Specificity.** For gene i and cell type c:
- pᵢᶜ = Φ( (x̄ᶜ − x̄ʳᵉˢᵗ) / √(σ²ᶜ/nᶜ + σ²ʳᵉˢᵗ/nʳᵉˢᵗ) ), on log-normalized expression;
- rᵢᶜ = fraction of cells in c with expression > 0;
- sᵢᶜ = pᵢᶜ·rᵢᶜ / Σ_c′ (pᵢᶜ′·rᵢᶜ′), normalized across cell types.

**Association.** OLS z_i = β0 + β1·s_iᶜ + ε. One-sided test of β1 > 0, then Benjamini–Hochberg
across cell types.

**Influential genes.** DFBETAS ≥ 2/√N.

**Published defaults.**
- MAGMA v1.09b, window 35 kb upstream / 10 kb downstream, 1000 Genomes EUR reference.
- scran size factors, then log2(x+1).
- Remove cells with >10% mitochondrial counts.
- Keep genes detected in ≥10 cells with mean log-expression ≥0.01.
- Keep cell types with ≥20 cells.

**Package.** R package `seismicGWAS`, repository github.com/ylaboratory/seismic. Install with
`remotes::install_github("ylaboratory/seismic")` (the README's alternative name may fail).
Functions: `calc_specificity`, `translate_gene_ids`, `get_ct_trait_associations`,
`find_inf_genes`. Bundled example data: `tmfacs_sce_small`, `t2d_magma`.

**THE PACKAGE SOURCE CODE IS GROUND TRUTH.** In M3, read `R/` of the package and confirm every
detail of the formula above (pooled "rest" vs pairwise comparison, variance denominator,
expression scale, internal filters). Align your implementation to the source and document it.

**Authors' processed data.** Zenodo 10.5281/zenodo.15582078, file `all_data.zip` (6.3 GB,
md5 cbb0b82b2ef0dfa4d7ebdfeed3930a28). It contains curated Tabula Muris, Tabula Sapiens v1 and
Saunders brain datasets, plus MAGMA gene z-scores for every trait the authors analyzed.

### 2.3 Tabula Sapiens 2.0 (TS2)
- 28 tissues: bladder, blood, bone marrow, eye, ear, fat, heart, kidney, large intestine, liver,
  lung, lymph node, mammary, muscle, ovary, pancreas, prostate, salivary gland, skin,
  small intestine, spleen, stomach, testis, thymus, tongue, trachea, uterus, vasculature.
- 24 donors (11 male / 13 female), aged 22–74.
- 1,093,048 droplet (10x) cells and 43,287 Smart-seq cells.
- 175 cell types; 701 tissue × cell-type populations.
- 10x chemistries: 3′ v3.1 and 5′ v2. Aligned to GENCODE v41 with Cell Ranger 7.0.1.
- Ambient RNA corrected with DecontX per 10x run. Consortium filters for droplet cells:
  ≥200 non-mitochondrial genes and ≥2,500 non-mitochondrial counts.
- Thymus contains contaminating fat and lymph-node cells (flag it).
- Data sources:
  - figshare DOI 10.6084/m9.figshare.27921984 ("Download all" = 53.21 GB);
    file list with md5 via `https://api.figshare.com/v2/articles/27921984/files`;
  - CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5;
  - GEO GSE306755;
  - `aws s3 ls --no-sign-request s3://czb-tabula-sapiens/`.
- Citation: Tabula Sapiens Consortium, Cell 2026, DOI 10.1016/j.cell.2026.08.010.

**CRITICAL LIMITATION.** TS2 has NO brain and NO spinal cord. The only central-nervous-system
tissue is the retina (eye: photoreceptors, Müller cells, retinal bipolar/horizontal/ganglion
neurons). There are no microglia, cortical neurons, dopaminergic neurons, motor neurons,
astrocytes or oligodendrocytes. This must be stated in the report and used in interpretation.

### 2.4 GWAS inputs
| Key | Study | Accession / source | Notes |
|---|---|---|---|
| AD_bellenguez2022 | Bellenguez 2022 | GWAS Catalog GCST90027158 | Stage I only. Includes UKB proxy cases. hg38. Paper reports stage I = 39,106 clinical + 46,828 proxy cases, 401,577 controls; verify against the file. |
| PD_nalls2019 | Nalls 2019 | GCST009325 | Public version EXCLUDES 23andMe. Take N from the file, not from the paper. |
| ALS_vanrheenen2021_EUR | van Rheenen 2021 | GCST90027164 (European) | 27,205 cases / 110,881 controls. Do NOT use GCST90027163 (cross-ancestry). Liability-scale SNP-h² ≈ 0.028, so low power is expected. |
| optional AD_kunkle2019 | Kunkle 2019, clinical only | NIAGADS NG00075 | p-values open, betas need a data request. If inaccessible, log it and move on. |
| optional PD_kim2024 | Kim 2024, multi-ancestry | GCST90275127 | Robustness only (LD mismatch). |

GWAS Catalog FTP pattern:
`http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/`.
List the directory, choose the harmonised file, and record the exact name and md5.

**Positive controls** (independent of the disease traits; they validate the pipeline):
- T2D → pancreatic β cell. Use the bundled `seismicGWAS::t2d_magma`.
- LDL cholesterol → hepatocyte. Use the MAGMA z-scores from the Zenodo bundle; inspect the trait
  list to find it.
- Optional: lymphocyte count → T/B cells, if present in the bundle.

### 2.5 Pre-registered predictions
Write these in `analysis_plan.md` in M1. NEVER enforce them in code.
- AD → myeloid cells (macrophages / monocytes / dendritic cells). This is a peripheral proxy,
  not microglia.
- PD → weak or null; possibly a myeloid or neutrophil signal.
- ALS → likely null (glutamatergic and motor neurons are absent; low power).

---------------------------------------------------------------------------------------------------
## 3. ARCHITECTURE

Two branches meet at a common gene universe.

**Atlas branch.**
1. Per-tissue streaming pass: 28 parallel jobs, the ONLY pass over cells.
2. Sufficient-statistics cube.
3. Specificity variants, computed algebraically from the cube in seconds.

**GWAS branch.**
1. Harmonize each GWAS.
2. MAGMA SNP→gene annotation, computed ONCE from reference-panel coordinates (no liftover).
3. MAGMA gene analysis per trait → z-scores and gene–gene correlations.

**Join.** Versioned Ensembl→Entrez mapping → common gene universe (protein-coding, autosomal,
present in the atlas and in every trait).

**Gates.** (G1) streaming ≡ package equivalence test; (G2) positive controls. Disease rules
depend on `results/qc/gates_passed.flag`.

**Analysis tracks.**
- (A) seismic package, primary.
- (B) vectorized engine for the sensitivity grid, proven equal to (A).
- (C) MAGMA gene-property analysis as an LD-aware complement.

**Output.** One long results table with provenance on every row. The report reads tables only.

**Why the cube.** For each base group (donor × tissue × cell type × assay) and each gene, store
n, Σx, Σx² and the number of non-zero cells. These quantities ADD across groups. Every
granularity, tissue exclusion, leave-one-donor-out, chemistry stratum or sex split is therefore
a summation of the cube, with no second pass over the cells. Only a change to cell QC or
normalization requires a new pass.

**Memory constraint.** R's dgCMatrix cannot hold more than 2³¹−1 non-zeros. The full TS2 matrix
is likely near or above that limit. Never load the full atlas into R or into RAM. Stream per
tissue, in row chunks.

---------------------------------------------------------------------------------------------------
## 4. REPOSITORY LAYOUT
```
seismic-ts2/
├── AGENTS.md                  # this brief
├── README.md                  # setup, one-command run, hardware, data access
├── analysis_plan.md           # M1, committed BEFORE any disease result exists
├── Snakefile
├── config/
│   ├── analysis.yaml          # all parameters (section 6)
│   └── inputs.tsv             # manifest (section 7.1)
├── envs/                      # py-atlas.yaml, r-seismic.yaml, magma.yaml (pinned versions)
├── src/seismic_ts2/           # importable Python: io.py, stats_cube.py, specificity.py,
│                              # ols.py, genes.py, gwas.py, results.py
├── workflow/scripts/          # thin wrappers called by Snakemake (py and R)
├── R/                         # R helpers: assoc.R, gates.R, influential.R
├── tests/                     # pytest + testthat (section 10)
├── docs/                      # INSPECTION.md, QUESTIONS.md, DEVIATIONS.md,
│                              # ACCESS_LOG.md, DECISIONS.md
├── benchmarks/                # Snakemake benchmark files (runtime, peak RAM)
├── logs/
├── data/                      # git-ignored: raw/, stats/, spec/, gwas/, magma/
├── ref/                       # git-ignored: g1000_eur.*, NCBI37.3.gene.loc, HGNC map
├── results/                   # associations.tsv, gp/, influential/, qc/, figures/
└── report/report.qmd          # PDF, ≤6 pages + appendix
```
`.gitignore`: `data/`, `ref/`, `*.h5ad`, `*.zarr`, `*.npz`, large logs.

---------------------------------------------------------------------------------------------------
## 5. ENVIRONMENT
- **Python ≥3.11:** numpy, scipy, pandas, anndata (≥0.10), h5py, zarr, pyarrow, statsmodels,
  pytest, snakemake (≥8), matplotlib.
- **R ≥4.3:** seismicGWAS (GitHub), SingleCellExperiment, scran, scuttle, data.table, arrow,
  testthat, clusterProfiler, org.Hs.eg.db.
- **MAGMA v1.10** binary from the CTG lab (cncr.nl/research/magma). Record its version and md5.
  Reference files: `g1000_eur.{bed,bim,fam}` and `NCBI37.3.gene.loc`; record their md5.
- One conda env per rule family, exported with exact versions (`conda env export --no-builds`).
- **Hardware:** ≥32 GB RAM recommended (16 GB is workable with chunking); ≥150 GB free disk;
  8+ cores.
- **Determinism:** one global seed in config; derive per-task seeds by hashing (seed, task id).

---------------------------------------------------------------------------------------------------
## 6. config/analysis.yaml (template — "AUTO" values are resolved in M2 and written back)
```yaml
project: {deadline: "2026-12-09", seed: 20261205}
atlas:
  release: "TS2.0_figshare_27921984"
  files: "AUTO"                      # per-tissue h5ad list from the figshare API
  counts_layer: "AUTO"               # must be the DecontX-corrected counts
  cols: {cell_type: AUTO, tissue: AUTO, donor: AUTO, assay: AUTO, sex: AUTO, gene_symbol: AUTO}
  droplet_assays: "AUTO"             # exact obs values for 10x 3' and 5'
  chunk_cells: 50000
  qc: {max_pct_mito: 10, min_cells_per_group: 20, min_donors_per_group: 2,
       gene_min_cells: 10, gene_min_mean_log: 0.01}
  normalization: {method: library_size_log2, target_sum: global_median}   # grouping-invariant
genes:
  universe: protein_coding_autosomal
  id_space: entrez
  mapping: hgnc_complete_set         # dated file; record date and md5 in inputs.tsv
  regions_grch37:
    MHC:  {chr: 6,  start: 25000000, end: 34000000}
    APOE: {chr: 19, start: 44400000, end: 46500000}
magma:
  version: "1.10"
  window: "35,10"
  reference: ref/g1000_eur
  gene_loc: ref/NCBI37.3.gene.loc
  p_floor: 1.0e-300
traits:   # role: disease | control ; source: gwas | precomputed_z
  AD_bellenguez2022:      {role: disease, source: gwas, accession: GCST90027158, ancestry: EUR}
  PD_nalls2019:           {role: disease, source: gwas, accession: GCST009325,  ancestry: EUR}
  ALS_vanrheenen2021_EUR: {role: disease, source: gwas, accession: GCST90027164, ancestry: EUR}
  T2D_bundled:            {role: control, source: precomputed_z, expected_cell_type: AUTO}
  LDL_zenodo:             {role: control, source: precomputed_z, expected_cell_type: AUTO}
variants:
  primary:        {group_by: [cell_type], assays: droplet, min_donors: 2}
  paper_defaults: {group_by: [cell_type], assays: droplet, min_donors: 1}
  fine:           {group_by: [tissue, cell_type], assays: droplet, min_donors: 2}
  no_testis:      {from: primary, exclude_tissues: [testis]}
  chem_3p_only:   {from: primary, assays: droplet_3p}
  lodo:           {from: primary, leave_one_donor_out: true}   # expands to 24 variants
analyses:  # applied on top of a specificity variant
  primary:       {}
  no_APOE:       {exclude_regions: [APOE]}          # AD only
  no_MHC:        {exclude_regions: [MHC]}
  spearman:      {method: spearman}                 # package option
  covariate_adj: {covariates: [log_nsnps, log_nparam_per_snp, mean_log_expr]}
  circshift_diag:{diagnostic: true, n_perm: 1000, within_chromosome: true}
stats: {fdr: 0.05, fdr_scope: trait_x_variant_x_analysis, dfbetas: "2/sqrt(N)"}
```
The `variants.primary` and `analyses.primary` entries define the PRIMARY result. Everything else
is labelled "sensitivity" or "diagnostic" in every table and figure.

---------------------------------------------------------------------------------------------------
## 7. DATA CONTRACTS

### 7.1 config/inputs.tsv (manifest)
Columns: `key, kind(atlas|gwas|reference|zenodo|mapping), source_url, accession, filename,
bytes, md5_expected, md5_observed, genome_build, ancestry, n_cases, n_controls, n_proxy,
access(open|registration|DUA|blocked), retrieved_utc, notes`.
A rule `verify_inputs` recomputes every md5 and fails on any mismatch.

### 7.2 Per-tissue stats file `data/stats/{tissue}.npz`
- `groups`: table with columns donor, tissue, cell_type, assay, sex.
- `genes`: Ensembl ID, symbol, gene type.
- `n` (G_groups,): number of cells per group.
- `S1`, `S2`, `NZ` (G_groups × n_genes): float64.
- Also store per-tissue QC counts.

### 7.3 Cube `data/stats/cube.zarr`
Concatenation of all tissues, with a consistent gene axis (union, zero-filled) and chunked
storage.

### 7.4 Specificity `data/spec/{variant}.parquet`
Genes (Entrez) × cell types, float64. Sidecar `{variant}.groups.tsv` with n_cells, n_donors and
tissues per cell type.

### 7.5 MAGMA outputs
`data/magma/{trait}.genes.out` and `.genes.raw`. For precomputed controls, a standardized
`data/magma/{trait}.z.tsv` with columns entrez, z, nsnps.

### 7.6 Results `results/associations.tsv` (long format, one row per test)
Columns: `trait, trait_role, accession, atlas_release, spec_variant, analysis, label
(primary|sensitivity|diagnostic), granularity, cell_type, tissue, n_cells, n_donors, n_genes,
beta, se, t, p, fdr, r2, n_influential, top_influential, config_sha256, git_commit,
inputs_digest, utc`.

---------------------------------------------------------------------------------------------------
## 8. MILESTONES

### M0 — Bootstrap (target: 5 Dec)
- Create the layout (section 4), envs (section 5), `.gitignore`, README skeleton, and an empty
  Snakefile with `rule all`.
- Install seismicGWAS and run its README example (`calc_specificity` on `tmfacs_sce_small`,
  `translate_gene_ids`, `get_ct_trait_associations` with `t2d_magma`, `find_inf_genes`). Save the
  output to `results/qc/package_example.tsv`.
- Read the package R source. Document in `docs/INSPECTION.md`, for every exported function used:
  exact signatures, argument defaults, the input formats (`str(t2d_magma)`), and the exact
  specificity formula as implemented.

**ACCEPT** when the example runs, the signatures are documented, and the envs are exported.

### M1 — Analysis plan and predictions (5 Dec; BEFORE any disease data are processed)
Write `analysis_plan.md` containing:
- question;
- primary definition (variant `primary` + analysis `primary`);
- every sensitivity and diagnostic analysis;
- gates;
- significance rule: analytic one-sided OLS + BH at FDR 0.05 within trait × variant × analysis;
- MAGMA gene-property as the complementary LD-aware check;
- the predictions from 2.5;
- the interpretation rules from section 11.

Commit it and record the commit hash in the README.

**ACCEPT** when the commit exists.

### M2 — Acquisition and inspection (5–6 Dec)
- Query the figshare API and record every file (name, size, md5) in `inputs.tsv`. Prefer the
  per-tissue h5ad files. Download them, plus the GWAS files, MAGMA reference files, Zenodo
  bundle and HGNC mapping. Verify all md5 values.
- For each h5ad, open it with h5py WITHOUT loading the matrices, and record in
  `docs/INSPECTION.md`:
  - X and layers: names, encoding (CSR/CSC), dtype, shape, nnz;
  - which layer holds the DecontX-corrected integer counts (check: non-negative values,
    near-integer, row sums vs obs total counts);
  - obs columns and their unique values (cell type, tissue, donor, assay, sex);
  - var columns (Ensembl ID, symbol, gene type).
- Check that the per-tissue cell counts sum to 1,093,048 droplet cells. If they do not, STOP.
- Report the total nnz and whether it exceeds 2³¹−1.
- Resolve every "AUTO" value in `analysis.yaml`, and list the TS2 labels for β cells,
  hepatocytes, macrophages, monocytes and the retinal types.
- For each GWAS file, record the header, row count, presence of rsID/N/frequency/INFO, genome
  build, and the minimum p-value (check for zeros).
- Log access status in `docs/ACCESS_LOG.md`.

**ACCEPT** when the manifest is verified and INSPECTION.md is complete.

### M3 — Atlas branch (6 Dec)
**Rule `tissue_stats` (one job per tissue).**
- Stream the counts layer in row chunks using
  `anndata.experimental.sparse_dataset` / `anndata.io.sparse_dataset` on the h5py group.
  If the matrix is stored CSC, record this and stream by converting chunks.
- Keep droplet cells only.
- Compute percent mitochondrial counts (symbols starting with "MT-") from the counts; drop cells
  above 10%.
- Normalize each cell by library size to the global median (computed in M2 from obs totals and
  stored in config), then apply log2(x+1).
- Accumulate n, S1, S2, NZ per base group using a sparse indicator matrix M (groups × cells):
  `S1 += M@X`, `S2 += M@X.multiply(X)`, `NZ += M@(X>0)`.
- Use float64 accumulators.
- Write the npz file and the QC JSON.

**Rule `merge_cube`.** Build `cube.zarr`.

**Rule `specificity` (per variant).**
- Aggregate base groups into target groups.
- Drop groups below min_cells or min_donors.
- Totals are computed over the retained cells of the variant (excluded tissues or donors are
  removed from both the group AND "rest").
- Apply the gene filters on those totals (detected cells ≥10, mean ≥0.01).
- Compute s per section 9.1 and write the parquet file.

**Gate G1 — equivalence.**
- Draw a seeded stratified subsample of 20,000 droplet cells from ≥5 tissues.
- Build an R SingleCellExperiment from your normalized log values and run `calc_specificity` with
  the same labels.
- Compute your streaming specificity on the same cells.
- Require max |Δ| < 1e-8 (or document float32 tolerance) and per-cell-type Spearman > 0.9999.
- Also run scran vs library-size normalization on this subsample and report the median
  per-cell-type Spearman. This is a sensitivity note, not a gate.

**ACCEPT** when G1 passes and `benchmarks/` shows runtime and peak RAM per tissue.

### M4 — GWAS branch (6 Dec)
**Rule `harmonize` (per trait).**
- Map columns to `SNP P N` (MAGMA input).
- Use rsIDs. If rsIDs are missing, map chr:pos within the file's build only if a lookup is
  available; otherwise log the loss and STOP if it exceeds 20%.
- Drop duplicated SNPs, p ∉ (0,1], and INFO < 0.8 if INFO exists.
- Floor p at 1e-300 and log the number floored. Better: recompute p from β/SE in log space when
  available.
- N: per-SNP N if present; otherwise effective N = 4/(1/N_cases + 1/N_controls) from the
  manifest, using `N=<int>`.
- MAGMA's SNP-wise mean model uses p-values only, so no allele alignment is needed.

**Rule `magma_annotate` (ONCE).**
`magma --annotate window=35,10 --snp-loc ref/g1000_eur.bim --gene-loc ref/NCBI37.3.gene.loc --out data/magma/g1000_35_10`
This uses the reference panel's GRCh37 coordinates, so no liftover is needed for any GWAS.

**Rule `magma_gene` (per trait).**
`magma --bfile ref/g1000_eur --pval data/gwas/{trait}.pval use=SNP,P ncol=N --gene-annot data/magma/g1000_35_10.genes.annot --out data/magma/{trait}`
- Log the percentage of GWAS SNPs matched to the reference.
- Sanity-check the top genes. Expected examples: AD → APOE/TREM2/BIN1/MS4A6A; PD → SNCA/LRRK2/
  GBA1/MAPT; ALS → C9orf72/UNC13A/TBK1. Report them; do not enforce them.

**Concordance check.** If the Zenodo bundle contains z-scores for a GWAS you also processed
(e.g., PD Nalls 2019 or AD Kunkle 2019), report the Pearson correlation of z. The target is
≥0.95. Investigate and document any shortfall.

**Controls.** Standardize the precomputed z files (T2D bundled, LDL from Zenodo) to section 7.5.

**ACCEPT** when all available traits have z-scores, QC JSON exists, and the losses are logged.

### M5 — Gene universe (7 Dec)
- Map atlas Ensembl IDs to Entrez using the dated HGNC complete set, or the package's
  `translate_gene_ids` if it supports Ensembl (decide in M0 and document).
- Drop one-to-many and many-to-one mappings, and log them.
- Universe = protein-coding ∩ autosomal ∩ in atlas after the gene filter ∩ present in ALL trait
  z files. Precomputed controls may use their own intersection, documented.
- Write `data/universe.tsv` and `results/qc/gene_overlap.tsv` (counts at each step).

**ACCEPT** when losses are logged and no Entrez ID is duplicated.

### M6 — Gate G2: positive controls (7 Dec)
- Run track A on variant `primary` for T2D and LDL.
- **PASS:** the expected cell type has FDR < 0.05 (and is ideally the top hit).
- If the β-cell group fails the min_cells / min_donors threshold, log it and rely on LDL plus a
  second available control.
- If a control fails, STOP and write the diagnostics.
- On pass, write `results/qc/gates_passed.flag` and `results/qc/gates_report.md`.

### M7 — Primary associations (7 Dec)
- Track A (package) for every disease trait × {primary, paper_defaults, fine}.
- Run `find_inf_genes` for every FDR < 0.05 association, or for the top 3 per trait if none
  reaches significance.
- GO enrichment of the influential genes (clusterProfiler, universe = gene universe), small table
  only.
- Append to `results/associations.tsv` with all provenance columns.

### M8 — Sensitivity, complement, diagnostics (7–8 Dec)
- **Track B (vectorized engine, section 9.2).** First prove it reproduces track A on the primary
  results (|Δβ| < 1e-10, identical p to numerical precision). Then run:
  - every specificity variant (no_testis, chem_3p_only, all 24 LODO);
  - every analysis (no_APOE for AD, no_MHC, spearman via the package, covariate_adj,
    circshift_diag).
- **LODO stability.** For each primary FDR < 0.05 association, report the fraction of the 24
  leave-one-donor-out runs that keep FDR < 0.05.
- **Track C — MAGMA gene-property.**
  - Write the covariate file: Entrez ID plus one column per cell type (primary specificity), plus
    `mean_log_expr`.
  - Run a one-sided positive model conditioned on mean expression, e.g.
    `magma --gene-results data/magma/{trait}.genes.raw --gene-covar data/gp/primary.tsv --model direction=greater condition-hide=mean_log_expr --out results/gp/{trait}`.
  - Verify the exact `--model` syntax with the MAGMA v1.10 manual first and document it.
  - Optionally add conditional models (macrophage | monocyte) for the top myeloid hits.

### M9 — Figures, report, reproducibility (8 Dec)
**Figures** (in `results/figures/`, generated only from tables):
- F1 rule graph (`snakemake --rulegraph | dot -Tpdf`);
- F2 atlas QC (cells and donors per cell type, chemistry mix);
- F3 positive controls;
- F4 heatmap of −log10 p (traits × top cell types, FDR marks);
- F5 ranked −log10 p per trait with the FDR threshold;
- F6 sensitivity forest plot (β ± SE across analyses and variants for top cell types);
- F7 influential genes (DFBETAS vs z).

**Report.** Render `report/report.qmd` → PDF (section 11).

**Reproducibility.** Clone into a fresh directory and run `snakemake --use-conda -j 8`. Results
must be identical; record the commit and runtime in the README.

---------------------------------------------------------------------------------------------------
## 9. SPECIFICATIONS

### 9.1 Specificity from sufficient statistics (align with package source in M0/M3)
For target group g within a variant with totals (N, T1, T2) over retained cells:
```
mean_g = S1_g/n_g                    var_g = (S2_g - S1_g**2/n_g)/(n_g - 1)
n_o = N - n_g
mean_o = (T1 - S1_g)/n_o             var_o = ((T2 - S2_g) - (T1 - S1_g)**2/n_o)/(n_o - 1)
den = sqrt(var_g/n_g + var_o/n_o)
p_g = Phi((mean_g - mean_o)/den)     # if den==0: p=1 if diff>0, 0 if diff<0, 0.5 if diff==0
r_g = NZ_g/n_g
s_g = p_g*r_g / sum_g'(p_g'*r_g')   # 0 if denominator == 0
```
Use float64 throughout; clip tiny negative variances (rounding) to 0.

### 9.2 Vectorized OLS (track B)
With z (G,) and S (G × C) on the universe:
```
Sc = S - S.mean(0)
zc = z - z.mean()
sxx  = (Sc**2).sum(0)
beta = Sc.T @ zc / sxx
sse  = (zc**2).sum() - beta**2 * sxx
se   = sqrt(sse/(G-2)/sxx)
t    = beta/se
p    = t_sf(t, G-2)                  # one-sided, beta > 0
r2   = beta**2 * sxx / (zc**2).sum()
```
DFBETAS, closed form, for gene i in cell type c:
```
h_i  = 1/G + Sc_i**2/sxx
e_i  = zc_i - beta*Sc_i
s_(i)= sqrt((sse - e_i**2/(1-h_i))/(G-3))
DFBETAS_i = Sc_i*e_i / ((1-h_i) * s_(i) * sqrt(sxx))
```
Validate against R `dfbetas(lm())` and `find_inf_genes`.

### 9.3 Covariate-adjusted model
Multiple OLS z ~ s_c + log(NSNPS) + log(NPARAM/NSNPS) + mean_log_expr. Test the s_c coefficient,
one-sided.

### 9.4 Circular-shift diagnostic
- Order genes by (chromosome, start).
- Within each chromosome, rotate z by an independent random offset; repeat 1,000 times.
- Empirical p = (1 + #{β_perm ≥ β_obs})/(1 + 1000).
- Always labelled "diagnostic"; never used for the significance decision.

---------------------------------------------------------------------------------------------------
## 10. TESTS (pytest + testthat; all must pass before M7)
- `test_stats_additivity`: stats of a union of random groups == sum of their stats (property
  test on random sparse matrices).
- `test_specificity_toy`: hand-computed toy example matches section 9.1.
- `test_specificity_equivalence`: gate G1 logic on a small fixture.
- `test_ols_vectorized`: matches statsmodels OLS and R `lm` (β, SE, p, DFBETAS).
- `test_gene_map`: no duplicated Entrez IDs; loss counts are written.
- `test_magma_input`: no p ≤ 0, no p > 1, N present, no duplicated SNPs.
- `test_results_schema`: all columns present; label ∈ {primary, sensitivity, diagnostic}.
- `test_package_example`: the README example reproduces `results/qc/package_example.tsv`.

---------------------------------------------------------------------------------------------------
## 11. REPORT CONTENT AND INTERPRETATION RULES
Maximum 6 pages plus appendix, mapped exactly to the mentor's four points.

1. **Data.**
   - GWAS table: study, accession, cohort, cases / controls / proxies, ancestry, build, access.
   - "Risk genes" = continuous MAGMA z over the universe (state N genes). A descriptive list of
     Bonferroni-significant genes (p < 0.05/N) is given per trait.
   - Atlas: release, cells, donors, filters, label column, chemistries, gene-universe counts.
2. **Setup.** QC tables; deviations from seismic defaults (min_donors=2, library-size
   normalization, streaming computation proven equivalent).
3. **Results.**
   - Gates first, then AD / PD / ALS.
   - Significance: analytic one-sided OLS + BH (primary); MAGMA gene-property (complement);
     LODO stability; sensitivity runs; diagnostics labelled as such.
   - Report β, SE, p, FDR and R² (a small R² is expected for polygenic traits).
4. **Reading.**
   - What is meaningful.
   - What is NOT trusted yet: cell types with few cells or a single donor; testis; borderline
     FDR; results that change under no_APOE or LODO.
   - Why PD and ALS may be weak: missing CNS cell types; GWAS power (ALS h² ≈ 0.028; PD public
     file without 23andMe); proxy cases in AD.
   - One follow-up question. Default: "Is the AD signal in peripheral macrophages the same gene
     program that drives the microglial association in brain atlases, i.e., pan-myeloid or
     microglia-specific?" Test by comparing influential genes against a human brain atlas.
5. **Data access statement and deviations.**

**Language rules.**
- Macrophage ≠ microglia.
- Association ≠ causation.
- No result is called "validated".
- Null results are reported plainly, with the reasons above.

---------------------------------------------------------------------------------------------------
## 12. SCHEDULE
- **Sat 5 Dec:** M0, M1, start M2 (launch downloads immediately).
- **Sun 6 Dec:** finish M2, M3 (G1), M4.
- **Mon 7 Dec:** M5, M6 (G2), M7, start M8.
- **Tue 8 Dec:** finish M8, M9, clean-clone rerun.
- **Wed 9 Dec:** final review by the human, then send.

If time runs short, cut in this order: circshift_diag → chem_3p_only → conditional MAGMA models
→ GO enrichment. Never cut: gates, primary analyses, no_APOE, LODO, track C, the access
statement.

---------------------------------------------------------------------------------------------------
## 13. STRETCH GOALS (only after section 14 is fully met; label as "extension")
- **Brain ablation.** On the Zenodo Tabula Muris FACS data (which contains brain), run AD/PD with
  and without brain cells. Measure where the signal moves when the true cell type is absent.
- **CNS positive controls** with the same MAGMA files, run in separate atlases (never merged):
  substantia nigra (Kamath 2022) for PD; adult human spinal cord (Yadav 2023) for ALS.
- **Retina** focus using the Human Retina Cell Atlas whole-cell subset.

---------------------------------------------------------------------------------------------------
## 14. DEFINITION OF DONE
- [ ] `snakemake --use-conda -j 8` reproduces every table and figure from a clean clone.
- [ ] Manifest verified; access log complete; INSPECTION, DEVIATIONS and QUESTIONS up to date.
- [ ] G1 and G2 passed and reported.
- [ ] `associations.tsv` contains primary, sensitivity and diagnostic rows with provenance.
- [ ] Track C results present.
- [ ] Report PDF (≤6 pages + appendix) answers the mentor's four points.
- [ ] All tests pass. Benchmarks recorded. README states hardware, runtime and commit.

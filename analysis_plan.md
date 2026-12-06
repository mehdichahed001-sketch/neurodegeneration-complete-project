# Analysis plan

## Question and inputs

Across the full Tabula Sapiens 2.0 droplet atlas, which cell types have higher
seismic expression specificity for genes with larger GWAS-derived association
scores for Alzheimer's disease (AD), Parkinson's disease (PD), and amyotrophic
lateral sclerosis (ALS)?

The planned GWAS inputs are Bellenguez 2022 Stage I (GCST90027158), the public
Nalls 2019 PD release excluding 23andMe (GCST009325), and the European
van Rheenen 2021 ALS release identified in the brief as GCST90027164. Verify
cohort, Stage I status, ancestry, genome build and sample counts against the
released files and their metadata before analysis. Use the harmonised AD and PD files and the original European ALS file
with per-variant `N_effective`. Verify the sample-size convention for each
release against MAGMA v1.10. Use rsIDs, MAGMA v1.10, European 1000 Genomes LD, and the reference-panel GRCh37
coordinates with a 35 kb upstream and 10 kb downstream window.

### 6 December amendment for primary MAGMA inputs

The human approved the common-variant protocol for primary PD MAGMA
and the same criteria for AD and European ALS before any definitive
MAGMA gene analysis or disease enrichment. Use strictly MAF > 0.01
from each checksum-verified GWAS release. Establish the common
eligibility denominator from the release before checking LD overlap.
Keep unique exact rsIDs with a unique same-chromosome match in the
EUR panel. Hold a trait when more than 20% of its independently
eligible common variants are unmatched. Record exclusions and the
unmatched count against both the eligible and full-release totals.

Use per-variant `N_cases + N_controls` for PD and `n_cas + n_con`
for AD. Use the original European ALS file's submitter-provided
stratum-summed `N_effective`. Check the fields against the full file
and stop the affected trait for unresolved sample sizes. The historic
all-variant PD audit remains archived. Under the approved protocol,
PD lead variants `rs34637584` (LRRK2, MAF 0.005) and `rs76763715`
(MAF 0.007) are excluded, and the other exclusions are recorded in
[the coverage audit](docs/INSPECTION.md#common-variant-coverage-results-for-approval).

Reference annotation and GWAS input preparation can proceed independently.
Definitive MAGMA gene analysis follows production G1 and the applicable
trait input checks. Disease cell-type enrichment still requires G1,
G2, and the common gene universe.

Use continuous MAGMA gene-level z-scores over the common protein-coding,
autosomal Entrez universe. Use GENCODE v41 GRCh38 for gene biotype and
autosomal status, and dated HGNC for Entrez. Audit versioned IDs, unmatched
features and ambiguous mappings. Require presence after atlas filtering and in all
three disease GWAS, using unambiguous versioned HGNC mapping. Record the
gene count for each stage and each model. Report Bonferroni-significant
MAGMA genes at p < 0.05/N separately as a descriptive list. Precomputed
controls can use trait-specific overlaps, with the universe recorded for each.

## Primary definition and inference

The primary combination is specificity variant `primary` and association
analysis `primary`. Include both droplet chemistries across all 28 tissues.
Use the DecontX-corrected counts confirmed in M2. Exclude cells with more
than 10% mitochondrial counts. Measure corrected library sizes over all measured genes during the first
streaming pass. Freeze the median of eligible positive corrected library
sizes across the atlas, then normalize to that target and transform with
log2(x + 1) in the second pass. Audit cross-tissue feature coverage before
merging the cube. Pool by cell-type label and require at least
20 cells and two donors in each group. In retained cells keep genes detected
in at least 10 cells with an unweighted mean of cell-type mean log-expressions of at least 0.01.
Compute specificity across retained groups using the package source as the
reference for G1. Record the differences between source behavior and the
brief in [DEVIATIONS.md](docs/DEVIATIONS.md).

For each cell type, Track A fits an intercept and a slope in the OLS regression
of MAGMA z on seismic specificity. Use the analytic one-sided t test of
H₀: β ≤ 0 against H₁: β > 0. Apply Benjamini–Hochberg within each trait ×
specificity variant × analysis. Use FDR < 0.05 for the primary significance
decision. Report β, SE, t, p, FDR, R², and the genes, cells, and donors tested.
The analytic test uses the OLS reference distribution, with gene-level
dependence addressed separately by the LD-aware MAGMA complement.

For Track A, use the package's positive slope DFBETAS cutoff above 2/√N.
Report influential genes for FDR-significant associations or for the top three
per trait when none reaches the threshold. Summarize GO terms against the
tested gene universe in a small descriptive table.

## Gates

- **G1.** Compare streaming and package specificity on the same seeded
  stratified set of 20,000 droplet cells drawn from at least five tissues,
  using identical normalized values, genes, labels, and filters. Apply the package's
  pooled-complement denominator, zero-variance behavior, and order checks. Require maximum
  absolute difference below 1e-8 and Spearman above 0.9999 for each cell type.
  Document any float32 tolerance if applicable. Also report the median
  cell-type Spearman comparing scran and library-size normalization on this
  sample. That comparison is a normalization sensitivity.
- **G2.** On `primary`, require FDR < 0.05 for pancreatic beta cells with
  bundled T2D MAGMA scores and hepatocytes with Zenodo LDL MAGMA scores.
  Record ranks. If the beta-cell group is ineligible by the pre-specified
  group filters, document this and use LDL plus a second available control,
  preferably the lymphocyte count signal in T or B cells. Hold disease
  association rules until the gates pass. A failed control stops analysis.

## Sensitivity and complementary analyses

Track A includes the primary, `paper_defaults`, and `fine` variants. First
check Track B against Track A on primary results. Require |Δβ| < 1e-10 and
p-values equal to numerical precision. Compare vectorized DFBETAS against
`lm` and the package calculations.

| Specificity variant | Change from primary |
| --- | --- |
| `paper_defaults` | Allow groups with one donor. |
| `fine` | Group by tissue × cell type. |
| `no_testis` | Exclude testis from the group and its complement. |
| `chem_3p_only` | Restrict to the 10x 3′ droplet assay. |
| `lodo` | Leave out each of the 24 donors in turn. For every significant primary association, report the fraction of these runs with FDR < 0.05 and disclose missing groups. |

Apply the association sensitivities to primary specificity and evaluate each
specificity variant with the primary association model. Keep these comparisons
anchored to the primary result.

| Analysis | Change from primary |
| --- | --- |
| `no_APOE` | For AD, exclude GRCh37 chr19:44,400,000–46,500,000. |
| `no_MHC` | Exclude GRCh37 chr6:25,000,000–34,000,000. |
| `spearman` | Use the package's one-sided Spearman option. |
| `covariate_adj` | Include log(NSNPS), log(NPARAM/NSNPS), and mean log-expression in the one-sided slope test. |
| `circshift_diag` | Order genes by chromosome and position. Rotate z independently within each chromosome for 1,000 seeded permutations. Compute empirical p = (1 + number of permuted slopes at least as large as observed)/(1 + 1,000). This is a diagnostic only. |

Track C uses a one-sided positive MAGMA gene-property analysis with the LD
structure from the MAGMA gene analysis. Test each primary cell-type
specificity while conditioning on mean log-expression. Conditional models of
related myeloid groups are optional. Compare direction and support across the
two methods and retain seismic OLS + BH as the primary significance rule.

## Predictions and interpretation

- **AD.** Expect a myeloid signal in macrophages, monocytes, or dendritic cells.
  These are peripheral populations. Treat apparent overlap with microglial
  biology as a follow-up hypothesis.
- **PD.** Expect weak or null enrichment. A peripheral myeloid or neutrophil
  signal is possible.
- **ALS.** Expect a likely null result given limited GWAS power and the absence
  of the relevant glutamatergic and motor-neuron populations.

These predictions are for interpretation. The analysis code will compute and
report results regardless of their direction or significance.

The report will give the source, accession, ancestry, build, access status,
case, control and proxy counts, atlas release, cells and donors, filters,
labels, assay mix, QC, and gene-universe sizes. Report both gates first,
followed by AD, PD and ALS. Treat large, donor-supported associations that
persist across key sensitivities and have complementary LD-aware support as
more informative. Interpret small groups, single-donor groups, testis,
borderline FDR, APOE-dependent signals, and unstable leave-one-donor-out
signals with particular care. Small R² values are expected for polygenic
traits. Report null results directly and interpret slopes as associations.

TS2 has retinal CNS cells and no brain or spinal cord. It lacks microglia,
cortical and dopaminergic neurons, motor neurons, astrocytes and
oligodendrocytes. Discuss ALS liability-scale SNP heritability of about 0.028,
the exclusion of 23andMe from the public PD input, and UKB proxy cases in AD
when weighing power and interpretation. Include a data access statement and
method deviations.

**Follow-up question.** Do influential genes for an AD signal in peripheral
macrophages also contribute to the microglial association in a human brain
atlas? Compare influential genes across the two independently analyzed
atlases to distinguish a shared myeloid program from a microglia-specific one.

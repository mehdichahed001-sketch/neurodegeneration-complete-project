# Final submission audit

Audited frozen scientific revision `a3f6ca7d8c4bab7c7594cb8415247cad91e6e98a`
on 6 December 2026. The audit was read-only for the methods, configuration,
result tables, report, and figures. It regenerated verification material in
a temporary directory.

## Findings to carry with the submission

- **Missing provenance field.** All 441 Spearman rows in the released association
  table have a missing `utc` value. Their code revision, configuration SHA-256,
  and input-manifest SHA-256 match the frozen release. The retained local
  robustness provenance record gives the batch timestamp
  `2026-12-06T18:49:21+00:00` at
  `data/associations/robustness_provenance.json`. It is a batch timestamp.
  The frozen association table still contains the missing row values.
  [Released association table](../results/associations.tsv.gz)
- **G2 precision.** The rounded G2 JSON displays the hepatocyte FDR as zero.
  The full-precision control table gives `1.3048205853123e-05`; the report
  and gate summary use the full-precision evidence. The T2D target FDR is
  `0.000119805410899039`.
  [Control association table](../results/qc/control_associations.tsv) ·
  [Rounded gate JSON](../results/qc/g2_controls.json) ·
  [Gate summary](../results/qc/gates_report.md)
- **Raw-data replay.** A fresh checkout reproduced the report from the shipped
  result tables and figures. With local raw inputs staged by symlink, a
  Snakemake dry run in the pinned runtime resolved 146 jobs. The
  `--use-conda` dry run stopped at `conda info --json` because the Conda CLI
  was absent from `PATH`. The full clean-checkout raw-data replay remains
  unverified. Regenerated rows may also carry new run timestamps and a new
  checkout revision. Compare scientific columns separately from run metadata.
  [Reproduction setup](../README.md#completed-enrichment-and-report)

## Report, statistics, and gates

| Check | Verified evidence |
| --- | --- |
| Main report | Four pages. Panel descriptions, cohort accessions and builds, study limitations, and the AD follow-up are present. The Bonferroni gene lists are supplied in the accompanying TSV. |
| Association release | 16,098 unique rows in 103 trait × specificity variant × analysis families. The gzip payload matches the local TSV. I recomputed BH for all families, checked one-sided OLS p-values against the reported t statistics, and recomputed all 441 Spearman p-values from ranked gene scores and specificity. |
| Primary results | AD has 18 of 147 hits, led by intermediate monocytes (FDR `5.0277e-16`). PD has 0 of 147 (lowest FDR `0.4550`) and ALS has 0 of 147 (lowest FDR `0.07345`). The report describes the PD and ALS findings as primary nulls and discloses both the fine-group and Spearman associations. |
| Robustness | All 18 AD primary hits remain significant after APOE-region exclusion. Sixteen hold in all 24 donor omissions and two in 23. TSP13 is the documented no-op. The complementary MAGMA model gives 20 AD, zero PD, and zero ALS hits. Its common universe has 14,857 genes per trait. The 441 circular-shift results remain diagnostic. |
| Descriptive gene lists | Recomputed membership against the common 14,857-gene universe with threshold `0.05 / 14857`. The published lists contain 177 AD, 61 PD, and 38 ALS genes. |
| G1 | Recompared the saved package and streaming matrices. Named axes and nonfinite masks matched across 71 cell types. The minimum Spearman correlation was `0.9999999999999998` and the maximum absolute difference was `5.5511e-16`. The scran comparison reproduced median `0.99714`. The earlier failed run remains in the package. |
| G2 | Recomputed control p-values on the saved atlas and control intersections and recomputed BH across 147 tests per control. The largest absolute p-value discrepancy was `2.08e-14`. T2D beta cells ranked first and LDL hepatocytes fifth. |
| Gene-loss amendment | Reconciled all 210 denominator rows against the approved 10% limit. The largest loss was 1.66%. The 238 excluded primary IDs match the difference between eligible mapped IDs and the common universe. For every excluded ID, the per-trait score and SNP-window flags match source files. There are 135 reference-location exclusions and 103 SNP-window exclusions. |
| Figures | Re-rendered F2–F7 from frozen source tables in temporary storage. All six PNGs matched byte for byte. Opened F1 and checked that the rule graph contains the loss, G1, enrichment gate, disease-model, and MAGMA gene-property nodes. The rebuilt report matched all page text and embedded figures. |

The report keeps the distinction between consortium-labelled ocular microglia
and brain microglia, acknowledges missing brain and spinal-cord cell types,
and preserves the proxy-case, GWAS power, and model-dependent sensitivity
limitations. The cohort counts agree with the references and the manifest.
[Atlas publication](https://pubmed.ncbi.nlm.nih.gov/42685689/) ·
[AD Stage I](https://pmc.ncbi.nlm.nih.gov/articles/pmid/35379992/) ·
[Public PD cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC8429416/) ·
[European ALS cohort and heritability](https://air.unimi.it/retrieve/dfa8b9a8-eefb-748b-e053-3a05fe0a3a96/van%20Rheenen%20W%20Nature%20Genetics%202021.pdf)

The manuscript gives the starting droplet total. The supporting QC records
24 atlas donors, 23 donors represented among the 970,711 cell-QC-eligible
droplets, and 954,287 cells in 147 primary groups. The two chemistries were
10x 3′ v3.1 and 5′ v2. G1 drew 20,000 cells across 28 tissues, then retained
19,193 cells after donor and group filters for its equivalence calculation.
[Atlas variant QC](../results/qc/gene_attrition.tsv) ·
[Atlas and gate inspection](INSPECTION.md)

I independently rehashed all 37 manifest payloads in the staged audit
checkout. All expected MD5 digests and byte counts matched. The separately
documented PD lead-SNP companion and MAGMA executable also matched their
expected SHA-256 and MD5, respectively.
[Input manifest](../config/inputs.tsv) · [Setup and input checks](../README.md)

The 20 Python tests passed. Both R testthat files passed, including the package
smoke test and the positive-control fixture. The smoke test emitted the known
R stack-imbalance messages. Association rows resolve to archived analysis code
`86fa965333f68718f9a17e858273e0724f14ec9d` (2,409 rows) and
`3b20e479ea94d71a85e785dbecb3278a9c7297af` (13,689 rows), both ancestors of
the audited revision. The configuration and input-manifest digests match the
files in both revisions. The common-variant protocol was committed before
disease fits, and the approved gene-loss amendment and G2 results were
committed before Track A. [Analysis plan](../analysis_plan.md) ·
[Approved gene-loss amendment](GENE_LOSS_AMENDMENT.md) ·
[Inspection and recorded deviations](INSPECTION.md)

## Submission files

The exact inventory lists all 197 Git-tracked files at the frozen scientific
revision, with repository-relative paths, local absolute paths, byte counts,
and SHA-256 hashes. It includes the executable workflow, package environments,
source, tests, QC, benchmarks, report source, figures, and released tables.
[Full file inventory](SUBMISSION_FILES.tsv)

| Item | Submission path relative to repository root |
| --- | --- |
| Four-page manuscript | [report/report.pdf](../report/report.pdf) |
| Main table, with primary, sensitivity, and diagnostic results | [results/associations.tsv.gz](../results/associations.tsv.gz) |
| Descriptive Bonferroni gene list | [results/qc/risk_genes.tsv](../results/qc/risk_genes.tsv) |
| Donor omission stability | [results/qc/lodo_stability.tsv](../results/qc/lodo_stability.tsv) |
| LD-aware gene-property results | [AD](../results/gp/AD_bellenguez2022.tsv) · [PD](../results/gp/PD_nalls2019.tsv) · [ALS](../results/gp/ALS_vanrheenen2021_EUR.tsv) |
| Influential genes and GO summaries | [results/influential/genes.tsv](../results/influential/genes.tsv) · [results/influential/go.tsv](../results/influential/go.tsv) |
| Gate evidence and exclusions | [results/qc/gates_report.md](../results/qc/gates_report.md) · [results/qc/primary_score_exclusions.tsv](../results/qc/primary_score_exclusions.tsv) |
| Source and reproduction instructions | [README.md](../README.md) · [Snakefile](../Snakefile) · [config/inputs.tsv](../config/inputs.tsv) |
| Audit supplements | [docs/SUBMISSION_AUDIT.md](SUBMISSION_AUDIT.md) · [docs/SUBMISSION_FILES.tsv](SUBMISSION_FILES.tsv) |

Share the PDF together with the repository snapshot and these two audit
supplements. Use the committed gzip as the association release. The local
uncompressed `results/associations.tsv` is a byte-identical decompression of
that file. Raw payloads, ignored intermediates, private runtime paths, and
cache directories are outside the submission inventory.

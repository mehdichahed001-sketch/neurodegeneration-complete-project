# Machine inspection — 5 December 2026

Performed after scaffold commit `3d002ae`, before any installation.

| Check | Observation |
| --- | --- |
| OS | Native Microsoft Windows 11 Professionnel, version 10.0.26300, 64-bit; PowerShell host, not WSL |
| `uname -a` | Unavailable: `uname` is not installed in this PowerShell environment |
| CPU | 6 physical cores, 12 logical processors |
| RAM | 31.32 GiB reported from `Win32_OperatingSystem.TotalVisibleMemorySize` |
| Free disk on project volume (`C:`) | 266.89 GiB |
| `curl -sI https://api.figshare.com/v2/articles/27921984` | Endpoint responded `HTTP/1.1 400 Bad Request`; network is reachable, although this HEAD request did not return success |

**Stop condition:** The current host is native Windows, as prohibited by the requested machine gate. No toolchain installation, M0 package example, M1 work, or M2 downloads were started.

## WSL2 bootstrap

The previous native-Windows stop was cleared. The project now runs on Ubuntu
24.04.5 LTS under WSL2, x86-64, with six available CPUs, 23 GiB RAM, 8 GiB swap
and 954 GiB free on the workspace filesystem. Disk exceeds the brief's target.
RAM exceeds its workable minimum and CPU count is below the recommendation.
Python 3.12.3 was available as `python3`. Conda and R were absent initially.

## seismicGWAS source inspected in M0

Upstream `ylaboratory/seismic`, commit
`1d29b5dea9f51132c246e6587d5eb7f4c2b769c2`, package version 1.0.0.
The README uses the bundled mouse FACS atlas and T2D MAGMA scores.

```r
calc_specificity(sce, assay_name = "logcounts", ct_label_col = "idents",
                 min_uniq_ct = 2, min_ct_size = 20, min_cells_gene_exp = 10,
                 min_avg_exp_ct = 0.1)
translate_gene_ids(sscore, from = "mmu_ensembl", to = "hsa_entrez",
                   gene_mapping_table = NULL, multi_mapping = "mean")
get_ct_trait_associations(sscore, magma, magma_gene_col = "GENE",
                          magma_z_col = "ZSTAT", model = "linear")
find_inf_genes(ct, sscore, magma, magma_gene_col = "GENE", magma_z_col = "ZSTAT")
```

- `calc_specificity` accepts a genes × cells SingleCellExperiment assay, with
  gene identifiers on the rows and cell-group labels in the specified colData
  column. It expects values already log-normalized and performs no
  normalization or mitochondrial QC. The result is a genes × groups
  `dgeMatrix`. It requires at least `min_uniq_ct` groups before and after
  dropping groups with fewer than `min_ct_size` cells. Among retained cells
  it keeps genes with at least `min_cells_gene_exp` nonzero values and an
  unweighted mean of group means at least `min_avg_exp_ct`.
- `translate_gene_ids` accepts a named `dgeMatrix`, `dgCMatrix`, or base
  matrix, and uses the internal mouse–human orthology table by default.
  A supplied table uses columns named by `from` and `to`. It drops unmatched
  IDs, removes duplicate pairs, and averages or sums sources per target.
  M5 will use a dated HGNC complete set to audit and reject ambiguous
  Ensembl-to-Entrez mappings in both directions.
- The association and influence functions take a named genes × groups
  specificity matrix and either a data frame (including a data.table) or
  a file path read by `fread`, with the specified gene ID and z-score columns.
  Both check the overlap, warn below 80%, stop if there is no shared gene,
  and use complete cases after joining by gene ID.
- `get_ct_trait_associations` fits an intercept and a specificity slope with
  `speedglm::speedlm`. For positive slopes the one-sided p-value is half the
  two-sided p-value. For nonpositive slopes it is one minus half the
  two-sided p-value. It returns `cell_type`, `pvalue` and BH-adjusted `FDR`,
  ordered by p-value and FDR. Its Spearman option is `model = "spearman"`
  and uses `cor.test(alternative = "greater", exact = FALSE)`, replacing a
  zero p-value with 2.2e-16.
- `find_inf_genes` matches the named group, runs `lm(zstat ~ specificity)`
  and returns `gene`, `specificity`, `zstat`, `dfbetas`, and
  `is_influential`, sorted by decreasing slope DFBETAS. The threshold is
  strictly positive and strictly greater than `2/sqrt(nrow(dt))`.
  It warns if the unadjusted one-sided association p exceeds 0.05.

For each retained group and gene, let `n` be the cell count, `S1` the sum,
`S2` the squared sum and `NZ` the count of strictly positive values. The
package uses `mean = S1/n`, `var = (S2 - S1^2/n)/(n-1)` and
`r = NZ/n`. It calculates the same mean and sample variance for the
**pooled** complement across all other retained groups, including
between-group variation. With complement size `n_o`, the normal score is

```text
z = (mean - mean_o) / sqrt(var/(n-1) + var_o/(n_o-1))
s = pnorm(z) * r / sum_over_groups(pnorm(z) * r)
```

The package applies neither negative-variance clipping nor custom
zero-denominator handling. In R arithmetic, 0/0 yields NaN, and an
undefined probability can propagate through a gene's normalization. The
package normalizes across groups separately for each gene.

## MAGMA executable

The legacy CTG download URL redirects to a web page. The [current CTG MAGMA
page](https://cncr.nl/research/magma/) links the author's repository. Its
[static Linux distribution](https://github.com/cadeleeuw/MAGMA/blob/main/program/magma_v1.10_static.zip)
contains an executable named `magma` at the root.

| Check | Observed |
| --- | --- |
| `magma --version` | MAGMA version: v1.10 (linux/s) |
| Archive MD5 | `e01c9ec24c7dd96d2f95477080bf7ad4` |
| Executable MD5 | `cd606493fbdce8c6c9e7374725b7d72d` |

## M0 environment checks

Python 3.11.18 imported NumPy, SciPy, pandas, AnnData, h5py, Zarr, PyArrow,
statsmodels, pytest and Matplotlib. Snakemake 9.27.2 completed a Conda-enabled
dry run of the empty `all` rule. Conda 26.10.0 produced the Linux environment
exports with `conda env export --no-builds`. The exports use portable
environment names in place of the temporary bootstrap paths.

The installed package loaded `tmfacs_sce_small` as 23,341 genes × 4,000
cells. Its only assay is `logcounts`, and `cluster_name` has no missing
values. The bundled mapping includes both `hsa_ensembl` and `hsa_entrez`.

`str(seismicGWAS::t2d_magma)` reports a data.frame with 17,460 rows and
nine columns. The observed names and storage types are:

```text
GENE    int
CHR     int
START   int
STOP    int
NSNPS   int
NPARAM  int
N       int
ZSTAT   num
P       num
```

The package help lists `END` for the end coordinate. The bundled object
uses `STOP`.

The first README example run on R 4.5.3 took 12.31 seconds and 1,298,112 KiB
peak resident memory. The group-size screen retained 3,331 of 4,000 cells and
50 of 131 groups. Of 23,341 atlas genes, 17,525 passed the detection screen
and 14,067 passed the average-expression screen. The mapper matched 12,266
mouse genes and returned 11,612 human IDs. The pancreatic beta-cell analysis
used 10,746 shared genes and flagged 134 as influential. The beta-cell group
led the 50 association tests at p = 1.7050e-6 and BH FDR = 8.5252e-5.
These counts characterize the bundled example.

The final R 4.5.3 export includes SingleCellExperiment 1.32.0, scran 1.38.1,
scuttle 1.20.0, clusterProfiler 4.18.4 and org.Hs.eg.db 3.22.0. All required
R namespaces loaded. The modern annotation packages replaced older Conda
builds that R 4.5.3 could not load. The final test reproduced the TSV with
three passing assertions. R emitted a stack-imbalance warning while loading
the SingleCellExperiment namespace on its own. The example ran to
completion, and its results matched the initial run. Recheck this warning
when running G1.

## M2 acquisition metadata

Figshare article 27921984, version 1, is titled Tabula Sapiens v2. Its file
endpoint returns 10 records at the default page size. With
`page_size=100`, the endpoint and the article metadata agree on 28 H5AD
files with matching supplied and computed MD5 values. The file sizes sum to
57,136,733,314 bytes (53.21 GiB). The file names identify per-organ objects
and include both 10x and Smart-seq in their names. The file inventory does
not establish cell counts, count layer, annotation columns, or encodings.
[Figshare inventory](https://api.figshare.com/v2/articles/27921984/files?page_size=100)

The GWAS Catalog publishes a `.h.tsv.gz` file with `is_harmonised: true`
and `genome_assembly: GRCh38` for each accession. Each file's checksum in
the metadata YAML agrees with the corresponding directory's MD5 list.

| Accession | Selected harmonised file | Published MD5 | Metadata sample |
| --- | --- | --- | --- |
| GCST90027158 | `35379992-GCST90027158-MONDO_0004975.h.tsv.gz` | `e2c8be73b5aa7698c5e8878ae607fe85` | 487,511 European. Cohort breakdown pending file inspection. |
| GCST009325 | `GCST009325.h.tsv.gz` | `e7f2654a34931bb9996fb0927cece282` | 482,730 European. Per-SNP N and cohort breakdown pending file inspection. |
| GCST90027164 | `34873335-GCST90027164-MONDO_0004976.h.tsv.gz` | `f3fbd125faa04ab26a6e10215472907b` | 138,086 European. Submitter notes specify a European meta-analysis and describe effective N. |

The PD and ALS original releases are GRCh37. The harmonised versions are
GRCh38. MAGMA annotation will use GRCh37 reference coordinates and GWAS
rsIDs as planned. The target ALS cohort in the brief sums to the 138,086
participants in the publisher's metadata. The case/control split is still
to be verified against cohort documentation.

The Zenodo bundle `all_data.zip` is 6,256,534,587 bytes and the CTG-linked
reference archive `g1000_eur.zip` is 505,745,085 bytes. Both records publish
MD5 values. The MAGMA author repository publishes Git blob SHA-1
`fdbba6069a17948aecc54aa3e8a7cb4e35868a5d` for
`NCBI37.3.gene.loc`, which is 678,086 bytes. The dated HGNC complete set
in the archive is `hgnc_complete_set_2026-12-04.txt`. Its Google Cloud
object metadata publishes an MD5 and pins the object generation.

The three YAML sidecar files themselves differ from their separate directory
MD5 entries. These sidecars are metadata observations. Each selected GWAS
payload has one consistent expected MD5 quoted both by the current sidecar
and by the directory ledger. Local payload verification is still required.

### GWAS header previews

The first 256 KiB of each compressed payload was readable. These
range requests establish headers only. Full-payload checksums, row counts,
minimum p-values, INFO and rsID completeness still need file-level QC.

- GCST90027158 (26 columns) `hm_variant_id`, `hm_rsid`, `hm_chrom`, `hm_pos`, `hm_other_allele`, `hm_effect_allele`, `hm_beta`, `hm_odds_ratio`, `hm_ci_lower`, `hm_ci_upper`, `hm_effect_allele_frequency`, `hm_code`, `variant_id`, `p_value`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `effect_allele_frequency`, `odds_ratio`, `ci_lower`, `ci_upper`, `beta`, `standard_error`, `n_cas`, `n_con`.
- GCST009325 (14 columns) `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `effect_allele_frequency`, `p_value`, `rsid`, `N_cases`, `N_controls`, `hm_coordinate_conversion`, `hm_code`, `variant_id`.
- GCST90027164 (24 columns) `hm_variant_id`, `hm_rsid`, `hm_chrom`, `hm_pos`, `hm_other_allele`, `hm_effect_allele`, `hm_beta`, `hm_odds_ratio`, `hm_ci_lower`, `hm_ci_upper`, `hm_effect_allele_frequency`, `hm_code`, `variant_id`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `effect_allele_frequency`, `beta`, `standard_error`, `p_value`, `odds_ratio`, `ci_lower`, `ci_upper`.

AD and ALS expose `hm_rsid` and PD exposes `rsid`. All three
have `effect_allele_frequency` and no INFO field. AD and PD expose
per-variant case and control columns. The harmonised ALS header has no
N field. A separate range request confirmed `N_effective` in the original European
GRCh37 file header. Its published MD5 is `705fa6657d75163d313138798ce9a579`.
The original payload still needs full verification before any join.

### Reference previews

The verified HGNC header includes `ensembl_gene_id`, `entrez_id`,
`symbol`, `location`, `locus_group`, and `locus_type`. The MAGMA
gene-location file is headerless, with six tab-delimited fields in
each of the first two records. The published record uses Entrez IDs
and GRCh37 gene boundaries.
[MAGMA gene locations](https://github.com/cadeleeuw/MAGMA#gene-location-files-updated-19092018)

### Ear H5AD inspection

`Ear_TSP1_30_version2d_10X_smartseq_scvi_Nov122024.h5ad` matched the
published MD5. The HDF5 metadata gives 3,055 cells × 61,806 genes in every
expression array. No atlas-wide matrices or UMAPs were computed.

| HDF5 path | Encoding | dtype | Stored entries |
| --- | --- | --- | ---: |
| `X` | CSR | float32 | 11,971,103 |
| `layers/decontXcounts` | CSR | int32 | 11,971,103 |
| `layers/log_normalized` | CSR | float32 | 11,971,103 |
| `layers/raw_counts` | CSR | int32 | 12,096,540 |
| `layers/scale_data` | CSR | float32 | 11,971,103 |

The consortium identifies `decontXcounts` as its ambient-corrected layer and
`cell_ontology_class` as its ontology-based cell-type label. The Ear file
has 16 values in `cell_ontology_class`, including macrophage, monocyte,
and intermediate monocyte. The other grouping columns observed are
`tissue` (Ear), `donor` (two levels), `assay`
(`10X_3Prime_v3.1`), and `sex` (female and male). All 3,055 Ear cells
have `ambient_removal = decontx`. These observations apply to this file.
[Consortium H5AD schema](https://tabula-sapiens.sf.czbiohub.org/organs)

The `var` fields are `ensembl_id` (versioned), `gene_symbol`,
`genome` (`Gencode_v41`), `mt`, `ercc`, `n_cells_by_counts`,
`mean_counts`, `pct_dropout_by_counts`, `total_counts`, `mean`,
and `std`, with `index` as the HDF5 row index. There is no gene
biotype field.

A seeded sample of 32 cells examined 110,497 stored DecontX entries.
All were positive integers. `obs.total_counts` matched raw-count row
sums for 32/32 cells and DecontX row sums for 0/32. The largest
absolute difference between the DecontX and `obs.total_counts` totals
was 4,436. This identifies the Ear `obs.total_counts` as a raw-library
quantity for the sampled cells. A DecontX-based global normalization
target still needs a documented source.

The Ear file settles neither the full atlas' droplet cell count nor its
total stored nnz. Atlas-wide schema fields, exact assay values, and
control cell types remain pending in config.

The later Skin H5AD inspection confirmed GENCODE v41, 17,786 total cells
and 15,757 droplet cells annotated `10X_3Prime_v3.1`. The corrected
CSR layer contains 44,056,413 stored entries and shares the verified
61,806-feature axis. All 32 sampled raw row sums matched
`obs.total_counts`, while one corrected row sum matched. The five
verified tissues contain 70,039 droplet cells and 198,686,296 stored
corrected-layer entries. These are partial acquisition counts.

The verified Pancreas H5AD contains 14,140 droplet cells annotated
`10X_3Prime_v3.1`. Its 61,806-feature DecontX CSR layer holds
56,818,533 stored entries. All 32 sampled raw row sums matched
`obs.total_counts` and none of the corrected sums matched. In
`obs.cell_ontology_class`, the T2D target is exactly
`type b pancreatic cell` and has `cell_ontology_id` `CL:0000169`.
The verified file contains 102 droplet cells with that label from two
donors before project QC. Gate eligibility and enrichment still
require the full atlas. [Cell Ontology term in CZ CELLxGENE CellGuide](https://cellxgene.cziscience.com/cellguide/CL%3A0000169)

The verified Liver H5AD contains 21,398 droplet cells among 22,214
total cells and records GENCODE v41. The DecontX CSR layer holds
62,769,831 stored entries on the same 61,806-feature axis. All 32
sampled raw row sums matched `obs.total_counts` and none of the
corrected sums matched. The LDL target is exactly `hepatocyte` in
`obs.cell_ontology_class` with `cell_ontology_id` `CL:0000182`.
There are 7,400 droplet cells from four donors with this label
before project QC. The LDL MAGMA scores still require the Zenodo archive.

### M2 review source checks

The [consortium reference tree](https://github.com/czbiohub-sf/tabula-sapiens/blob/master/README.md)
identifies `gencode_v41_cellranger.tar.gz` for TS2. The
[GENCODE v41 release](https://www.gencodegenes.org/human/release_41.html)
identifies GRCh38, and the [official checksum ledger](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/MD5SUMS)
reports `707dc0ded2f7d583105797c742cb994a` for the comprehensive GTF.
The [consortium H5AD documentation](https://tabula-sapiens.sf.czbiohub.org/organs)
identifies `layers/decontXcounts`. Ear's sampled `obs.total_counts` match
its raw layer. Corrected totals will be computed directly.

The first three checksum-verified tissue files share exactly 61,806
versioned feature IDs with the same symbols. GENCODE matches all 61,806
exactly and there are no duplicate stable IDs after version stripping.
No features required zero-filling. The inspection is a three-tissue
checkpoint and will be repeated across all 28 inputs.

| Tissue | Total cells | Droplet cells | Assays observed |
| --- | ---: | ---: | --- |
| Ear | 3,055 | 3,055 | `10X_3Prime_v3.1` |
| Kidney | 11,376 | 11,024 | `10X_3Prime_v3.1`, `SS2` |
| Testis | 7,513 | 7,513 | `10X_3Prime_v3.1` |

The checked corrected layers hold 73,137,431 stored entries across these
three tissues. In each tissue, raw row sums matched all 32 sampled
`obs.total_counts` entries. The corrected row sums matched 2/32 in Ear
and 0/32 in Kidney and Testis in this independently seeded review sample.

The dated HGNC file includes 42,009 complete Ensembl–Entrez pairs with
zero duplicate pairs. Eight pairs involve nonunique Ensembl or Entrez
IDs, affecting four of the audited atlas features. Of the 61,806
features, 41,686 have an unambiguous Entrez match and 20,120 lack one.
GENCODE classifies 19,085 features as autosomal protein-coding, of
which 18,519 have an unambiguous Entrez match (97.03%). These figures
audit mapping coverage. The M2 audit retains all expression features.

### MAGMA and sample sizes

The completed EUR reference archive passed its publisher MD5, ZIP CRC
and structural PLINK checks. The archive README describes a European
subset of the 1000 Genomes Phase 3 release. The BED is SNP-major. Its
2,855,798,067 bytes agree with 22,665,064 SNPs and 503 samples. The
synonym table's header specifies the `rs` prefix and dbSNP release 154.
The archive README lists release 151, so the member header identifies
the actual table included in this archive.

| Archive member | Observed MD5 |
| --- | --- |
| README | `418e40f09599b5bf3383c143883cecbe` |
| g1000_eur.bed | `543f92fba6ffe987dabf848b169c968d` |
| g1000_eur.bim | `48fbc06e2ec736fbcc58989cb1727322` |
| g1000_eur.fam | `6935b96c7e6f2a8f6122a049969bd0b8` |
| g1000_eur.synonyms | `20bec936edd22cda6c76fbb7e06773d7` |

The [official MAGMA v1.10 manual](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)
allows the PLINK BIM directly with `--snp-loc` (page 5). Page 8
recommends `ncol` when per-SNP sample sizes are available and describes
total cases plus controls for a constant case–control `N`.

| Trait | Planned sample-size source | Evidence and remaining checks |
| --- | --- | --- |
| AD | Per-variant `n_cas + n_con` via `ncol` | Harmonised header verified from the prefix. Stage I paper reports 39,106 clinical cases, 46,828 proxy cases and 401,577 controls. Their sum is the 487,511 participants in the accession metadata. Verify per-variant completeness and range on the complete payload. |
| PD | Per-variant `N_cases + N_controls` via `ncol` | Public harmonised header verified from the prefix. Catalog reports 482,730 participants. Establish the public cohort counts and per-variant range from the complete payload. |
| ALS | Original EUR per-variant `N_effective` via `ncol` | The submitter defines the field as the sum of `4 × Ncases × Ncontrols / (Ncases + Ncontrols)` across strata. The ALS paper reports effective N for its EUR downstream analyses and uses FUMA/MAGMA v1.6 for gene aggregation. The v1.10 manual documents `ncol` as a per-SNP sample-size input. It does not discuss the stratum-summed scale explicitly. Verify finite positive values and their range on the complete payload. The paper confirms 27,205 cases and 110,881 controls in the European analysis. |

[AD Stage I paper](https://www.nature.com/articles/s41588-022-01024-z)
and [ALS European analysis](https://www.nature.com/articles/s41588-021-00973-1)
independently corroborate the cohort counts above.

The MAGMA v1.10 manual describes a plain-text SNP and p-value table with
per-SNP `ncol` (page 8). It also describes automatic loading of a
`[DATA].synonyms` file (page 9) and specifies that each row contains a
complete synonym group (page 26). The preflight counts direct BIM
matches, synonym candidates and uncovered SNPs. MAGMA's own match and
post-annotation counts will be needed to measure actual losses.

The public PD cohort total in the Catalog is an upper bound for the
sample-size audit. The input convention uses the two file columns for
each SNP. The maximum observed case and control counts and their joint
distribution still require the complete file. No cohort-level split
was inferred from the full publication's sample counts. [PD accession](https://www.ebi.ac.uk/gwas/studies/GCST009325)

The bundled T2D control was standardized from seismicGWAS 1.0.0.
All 17,460 source rows had valid gene IDs, finite z-scores and positive
SNP counts. There were no duplicate Entrez IDs. This prepares the
control input for G2.

The complete original European ALS payload contained 10,461,755 rows.
Every row had a positive per-variant `N_effective` between 40,949 and
80,713. The minimum p-value was `9.979e-43`. No rows had missing or
invalid p-values or sample sizes. The file includes frequency and has
no INFO column. Harmonization removed 22,189 rows without a usable
rsID and retained 10,439,566. The EUR LD audit found 9,448,623 direct
BIM matches and 85 additional synonym candidates. The resulting lower
bound on loss is 9.68% of the original rows, clearing the 20% preflight
threshold. These counts precede MAGMA and gene annotation.

### R warning investigation

In a fresh R 4.5.3 process, loading the example via the package reproduced
stack-imbalance warnings during lazy data/SingleCellExperiment loading.
In a separate process that loaded the SingleCellExperiment 1.32.0
namespace before the example, the stack warning did not occur. Both
reproduced the tracked TSV byte-for-byte (SHA-256
`64d6798994e5e7bee99708a6e57ad0e5041310247eef6425114c66f65a529698`).
The sandbox also emitted a separate `timedatectl` warning during
`sessionInfo()`. Session records are in
`logs/m2_package_fresh_session.txt` and `logs/m2_package_session.txt`.
The stack warning remains reproducible. The installed calc_specificity
formals and body match the pinned local source checkout exactly.

### M3 fixture checks

The verified Ear fixture retained 3,006 of 3,055 droplet cells. The
mitochondrial filter removed 49 cells, and all droplet libraries had
positive corrected totals. The eligible corrected library counts had
median 11,354.5, quartiles 6,243.25 and 18,586.75, minimum 2,526 and
maximum 248,059. Both streaming passes covered 61,806 measured genes.
The second pass returned 24 base groups. The fixture median is local to
Ear. The production target remains the median of eligible cells from
all 28 tissues.

The small package comparison exercises identical named axes and
missingness, a constant-expression gene, unequal group sizes, expression
and detection filters, and rejection of a numerical mismatch. An isolated
Snakemake run used 250 sampled cells from five synthetic tissues with
1,300 genes and three scored groups to verify the end-to-end M3 path. The
package comparison covered 3,900 finite values. Maximum absolute
difference was `6.661338147750939e-16` and each group had Spearman 1.0.
The fixture's scran comparison had median Spearman 0.9999436. Zarr 3
requires local socket pairs for asynchronous I/O. The managed sandbox
blocked socket pairs, and the isolated workflow completed with authorized
execution outside that sandbox. The synthetic fixture outputs are
software checks. The production TS2 G1 flag was not generated.

## PD preflight recovered after shutdown

The pre-shutdown Snakemake logs show that the completed public PD file
contained 17,443,094 rows. It has `rsid`, `effect_allele_frequency`,
`N_cases` and `N_controls` and no INFO field. The harmonised file is
GRCh38. Minimum raw p was 3.007e-41. There were no zero or invalid
p-values. Per-variant case and control sums ranged from 528 to 482,730.
Cases ranged from 363 to 33,674 and controls from 165 to 449,056.
These are ranges over variants in the public file. Harmonization removed
41 rows without a usable rsID and 44 duplicate SNPs.

Of the 17,443,009 prepared SNPs, 13,456,769 matched the EUR BIM directly
and 12,939 were reference synonym candidates. The other 3,973,301
prepared SNPs had neither kind of match. Even crediting all candidates,
the lowest possible loss relative to the original payload is
3,973,386 SNPs (22.78%). Snakemake stopped at `verify_ld_overlap`.
The harmonization and LD JSON logs are under `logs/harmonize/` and
`logs/verify_ld_overlap/`. The restart audit rechecked the raw PD
payload and reference member hashes. This is a recovered preflight result.

The GWAS Catalog metadata identifies `GCST009325.h.tsv.gz` as
1-based GRCh38 and the original `GCST009325.tsv` as 1-based GRCh37.
The harmonised payload has `chromosome`, `base_pair_location`,
`effect_allele` and `other_allele`. The EUR BIM has PLINK's six
fields in chromosome, SNP ID, genetic distance, GRCh37 position and
two allele columns order. The MAGMA synonym file specifies an `rs`
prefix and dbSNP build 154. The audit keeps the harmonised payload as
its denominator and uses UCSC's reciprocal assembly chains.
[Catalog harmonisation documentation](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/)
· [UCSC chain and liftOver documentation](https://genome.ucsc.edu/FAQ/FAQdownloads.html)

The coordinate rule reads both chain files from `ref/pd-coordinate-audit`.
Their publisher MD5s are listed below. Install
`bioconda::ucsc-liftover=502=ha7d8dd5_0` at
`ref/pd-coordinate-audit/lift-env`. The Linux package MD5 is
`36faa2f33c8f257ef2a4d8bcd3e463a0`. The rule verifies the executable
SHA-256 `f6db0d9006f25f22b88184078526b84d74a846cf88a866282ce10df72b0dd73f`.
Use the UCSC liftOver `-multiple` option in both directions to detect
ambiguous coordinate projections.

| Chain | Publisher MD5 | Publisher file |
| --- | --- | --- |
| hg38 to hg19 | `ff3031d93792f4cbb86af44055efd903` | [hg38ToHg19.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz) |
| hg19 to hg38 | `35887f73fe5e2231656504d1f6430900` | [hg19ToHg38.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) |

The full Snakemake diagnostic completed on the selected PD payload.
All losses use the original 17,443,094 rows as the denominator.

| Stage | Retained or newly matched SNPs | Original rows still excluded or unmatched |
| --- | ---: | ---: |
| Harmonization | 17,443,009 retained | 85 |
| Exact rsID | 13,456,769 matched | 3,986,325 |
| MAGMA synonyms | 12,938 additional matches | 3,973,387 |
| Reciprocal coordinate and allele match | 924 additional matches | 3,972,463 |

One of the 12,939 synonym candidates had ambiguous reference
targets. Of the 3,973,301 eligible coordinate candidates, 3,972,124
had no reference variant at the projected position, 64 had no
forward lift, 15 had no reverse lift, 161 disagreed on round trip,
eight projected outside the target autosomes, one had a different
allele pair and four targeted a reference row already claimed.
The other 924 matched uniquely. As a check on the coordinate
procedure, 13,386 of 13,403 sampled exact-rsID matches returned
the same EUR reference row. Sixteen had allele mismatches and one
disagreed on round trip.

The accepted total is 13,470,631. The final loss is 22.7738%, above
the 20% stop threshold, so the PD LD preflight stamp stays absent.
The prepared PD input had the same SHA-256 before and after the
diagnostic. The full trace is in `logs/audit_pd_coverage.qc.json`
and `data/gwas/PD_nalls2019.coverage.json`.

## Atlas metadata after acquisition resumed

Atlas-scope inspection reverified the checksums of 17 tissues plus
GENCODE and HGNC. These files contain 397,425 droplet cells and
1,286,183,338 stored corrected-layer entries. The 17 tissues shared
all 61,806 versioned features, each matching GENCODE v41. The verified
assay and method pairs were `10X_3Prime_v3.1` and `10X_5Prime_v2`
with method `10X`, and `SS2` with method `smartseq`. Both droplet
chemistries were observed in Bone Marrow and Thymus. The configured
labels will be checked against all 28 tissues before G1.

The shared annotation axis had 19,085 protein-coding autosomal
features, including 18,519 with an unambiguous HGNC Entrez mapping.
This is input metadata QC. Production atlas totals, normalized
expression statistics and G1 are pending the full atlas.

## Common-variant diagnostic input contract

The selected PD release exposes `chromosome`, `base_pair_location`,
`effect_allele`, `other_allele`, `rsid`, `effect_allele_frequency`,
`p_value`, `N_cases` and `N_controls`. The Catalog metadata lists
European ancestry, GRCh38, and 482,730 participants. The public-release
description in Dube et al. independently reports 33,674 diagnosed or
UK Biobank proxy cases and 449,056 controls, with both 23andMe and
Nalls et al. 2014 excluded. The 18,618 UK Biobank proxies reported for
this public meta-analysis imply 15,056 diagnosed cases. Release-wide
counts are distinct from each variant's contributing sample count.
The audit reads the per-variant fields and uses their sum under the
existing MAGMA input convention. [GCST009325](https://www.ebi.ac.uk/gwas/studies/GCST009325)
· [Dube et al., public input provenance](https://pmc.ncbi.nlm.nih.gov/articles/PMC7379325/)
· [Nalls et al., public-data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC8422160/)
· [Published proxy count](https://ddd.uab.cat/pub/artpub/2019/223586/223586.pdf#page=11)

The original European ALS file has the same coordinate, allele, rsID and
frequency field names as PD, plus submitter-provided `N_effective`.
The submitter defines its frequency as pooled across cases and controls
and its per-variant sample size as effective N summed over strata. The
verified AD header prefix exposes `hm_rsid`, `hm_chrom`, `hm_pos`,
`hm_effect_allele`, `hm_other_allele`, `hm_effect_allele_frequency`,
`p_value`, `n_cas`, and `n_con`. The full AD file requires MD5 before
the diagnostic. Harmonisation brings the AD alleles and frequency onto
the same representation. The NCBI37.3 gene file has six tab-separated
fields (Entrez ID, chromosome, start, end, strand, symbol).

The published PD sentinel input is PGS Catalog `PGS000902` (Nalls
`PRS90_PD`). Use its 90 `rsID` entries. The file reports an
unspecified assembly and supplies effect weights. The diagnostic
uses only exact IDs. The downloaded gzip SHA-256 is
`575219c7939b256d1ce4b450c929840836ddf2cec164c51f41d6e6ec4b3c7c0b`.
[PGS Catalog scoring file](https://www.pgscatalog.org/score/PGS000902/)

The historical audit is archived byte-for-byte in
`results/qc/PD_nalls2019.original_coverage.json` with SHA-256
`2da3d2f941b3db912efcd6f9022ff328b4780bd6df86924f5bdfffcef91e20cb`.
The existing prepared PD input SHA-256 is
`1b101fcf5d495bb59c38c55081aef14ca8fe3b3b3c47fb521f6fa59a036579e2`.

## Common-variant coverage results for approval

The predefined diagnostic used the same strict MAF > 0.01 criterion
and 20% stop threshold for each selected release. Exact reference
coverage was computed after establishing eligibility from the GWAS.
The original PD all-variant stop remains recorded separately.

| Selected release | Original rows | Eligible common | Exact EUR matches | Eligible unmatched |
| --- | ---: | ---: | ---: | ---: |
| PD GCST009325 | 17,443,094 | 8,286,389 | 8,140,592 | 145,797 (1.7595%) |
| European ALS GCST90027164 original | 10,461,755 | 7,143,348 | 7,075,443 | 67,905 (0.9506%) |
| AD GCST90027158 | Pending full download and MD5 | Pending | Pending | Pending |

PD and ALS had zero missing or invalid GWAS allele frequencies in
their complete inputs. PD had 42 rows in duplicate coordinate/allele
groups and 44 rows sharing rsIDs. After excluding the variant duplicate
rows, the frequency cut excluded a further 9,156,663 PD rows. The
remaining common PD losses were 145,780 absent exact reference IDs,
15 missing rsIDs and two repeated release rsIDs. ALS had no duplicate
coordinate/allele or rsID rows. Its frequency cut excluded 3,318,407
rows, and the eligible losses comprised 67,701 absent reference IDs
and 204 missing rsIDs.

PD coverage varied by chromosome. Eligible losses ranged from
4,230 of 309,061 (1.37%) on chromosome 13 to 19,480 of 536,180
(3.63%) on chromosome 5. For genome-wide significant PD variants
(`p < 5e-8`), 260 of 3,415 eligible variants were unmatched (7.61%).
For European ALS, 3 of 468 eligible genome-wide significant variants
were unmatched. The per-trait diagnostic JSON retains the full
chromosome and p-value strata.

Of the 90 published PD lead signals, 88 were present by exact rsID
in the public release, 86 met common eligibility, and all 86 of
those matched the EUR BIM. Two leads were absent by exact rsID
(`rs62333164` and `rs112485576`). Two present leads fell below the
frequency cut, `rs76763715` (MAF 0.007) and `rs34637584` (MAF 0.005).
The latter had p = 1.329e-12 in the public release. Twenty-one of the
published leads reached p < 5e-8 in the public release, with 20 of
them retained by the common diagnostic. This is lead-SNP coverage
for the broader discovery study's published signals.

The EUR reference populated 19,142 of 19,210 gene windows. PD
exact matches populated 18,283 windows before the frequency cut
and 18,246 after it. SNP–gene pairs fell from 9,283,940 to
5,485,828. The corresponding ALS totals were 18,052 to 18,047
windows and 6,354,167 to 4,708,530 SNP–gene pairs. These counts
come from fixed positional windows, and each SNP may contribute
to more than one window.

Across the PD payload, observed `N_cases` was 363–33,674 and
`N_controls` was 165–449,056. The largest observed per-variant
sum was 482,730 with components 33,674 and 449,056 in the same
row. Both fields were positive integers for every row. The
release-wide maximum remains an upper bound. Each variant uses
its own counts. No study-wide effective N was substituted.

## Approved primary MAGMA input checkpoint

The checksum-verified Linux MAGMA v1.10 executable accepted the
EUR BIM directly with `--snp-loc` and the fixed 35 kb upstream and
10 kb downstream windows. The shared reference annotation mapped
12,184,922 of 22,665,064 reference SNPs to 19,142 gene windows.
The remaining reference SNPs lie outside the annotation windows.
Reference annotation used no disease summary statistics.

The approved protocol produced the following primary input tables.
The PD and ALS denominators and coverage rates agree with the earlier
diagnostic. Their retained p-values and sample sizes matched the
original prepared tables for their rsIDs. AD was checked directly
against the harmonised source by rsID.

| Release | Independently eligible | Unmatched | Primary SNPs written | Exported per-variant N |
| --- | ---: | ---: | ---: | --- |
| PD GCST009325 | 8,286,389 | 145,797 (1.7595%) | 8,140,592 | `N_cases + N_controls`, 794–482,730 |
| European ALS GCST90027164 | 7,143,348 | 67,905 (0.9506%) | 7,075,443 | `N_effective`, 40,949–80,713 |
| AD GCST90027158 | 8,533,294 | 612,460 (7.1773%) | 7,920,834 | `n_cas + n_con`, 42,140–487,511 |

MAGMA v1.10's decision to discard SNPs with submitted N < 50
was observed in the isolated command check. All three prepared inputs
have zero such rows. The production gene rule logs MAGMA's actual
valid reference SNP count against the independently eligible
denominator and applies the same 20% limit. A dry run showed that
production gene analysis requires the G1 output. The isolated
command check used synthetic genotypes and p-values. The original
PD coverage JSON and prepared input retained their recorded hashes,
and the new PD input excludes LRRK2 `rs34637584` and
`rs76763715`. [MAGMA v1.10 manual](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)

## Positive-control archive and package input schema

A bounded byte-range request to the pinned Zenodo archive returned
HTTP 206 with the expected 6,256,534,587-byte total. Its ZIP central
directory identified these MAGMA gene tables.

| Control | Exact ZIP member | Member CRC32 |
| --- | --- | --- |
| LDL | `all_data/processed_gwas/tm_gwas/zscore/LDL_q.genes.out` | `1f9853ca` |
| Lymphocyte count | `all_data/processed_gwas/tm_gwas/zscore/Lymphocyte_count.genes.out` | `a6aeffe4` |

Separate bounded requests read both members through ZIP
decompression and CRC checking. Each header was
`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`. LDL had 19,233
rows and lymphocyte count had 18,509. Both tables had unique gene IDs,
finite z-scores and positive SNP counts. Production control preparation
follows the full archive MD5 check. The package reads a named specificity
matrix and a MAGMA data frame with the configured ID and z-score
columns and returns `cell_type`, `pvalue` and `FDR` computed across
its tested cell types. Atlas metadata already shows the exact
labels `b cell` and `t cell` for the contingency lymphocyte control.
[Published archive](https://zenodo.org/records/15582078)

The complete 6,256,534,587-byte ZIP passed publisher MD5
`cbb0b82b2ef0dfa4d7ebdfeed3930a28`. Its central directory contains
80 entries. Both control members above passed CRC again when read
from the completed archive.

## Full AD payload and input QC

The open Bellenguez Stage I harmonised GRCh38 payload
`35379992-GCST90027158-MONDO_0004975.h.tsv.gz` contains 21,101,022
rows. It passed gzip integrity and publisher MD5
`e2c8be73b5aa7698c5e8878ae607fe85` at 1,140,755,970 bytes.
The audit used `hm_rsid`, `hm_chrom`, `hm_pos`, the harmonised
allele fields, and `hm_effect_allele_frequency`. The file supplies
`p_value`, `beta`, `standard_error`, `n_cas` and `n_con`. The
header contains no INFO field. It reports one zero p-value, for
`rs747519137`. That row is absent from the export, which required
zero p-value floors. An independent full-source comparison found
the exact per-variant N and p-values within floating-point rounding
for all 7,920,834 exported rsIDs.

The full-release bounds are 20,301–85,934 for `n_cas` and
21,839–401,577 for `n_con`. Both fields were positive integers
for every row. The observed maximum of 487,511 uses 85,934 cases
and 401,577 controls in the same variant, consistent with the
clinical plus proxy case total in the study metadata. The
primary MAGMA table uses the sum from each variant's own row.

The sequential exclusions were 105,041 unusable coordinates
or allele pairs, 7,510 duplicate variants and 12,455,177 rows
at or below MAF 1%. No other release-QC exclusions remained.
Among the 8,533,294 independently eligible variants, 16 lacked
an rsID, 6,574 had a repeated release rsID, 605,869 lacked an
exact EUR reference rsID, and one disagreed on chromosome.
The 612,460 unmatched variants were 7.1773% of eligible variants
and 2.9025% of all release rows. The accepted table SHA-256 is
`e264847735fa2a6ddc753a315900d46dbdb2c28f60165c1d3bda8ce80a83891b`.

## Atlas acquisition at 25 tissues

Checksum and H5AD metadata inspection covered 25 tissue files.
All 25 contain the same 61,806 genes. Their aggregate is 951,132
droplet cells and 3,055,756,620 stored entries in the corrected
layer. Bladder has 64,214 droplet cells and 260,140,721 corrected
stored entries. Lymph Node has 126,119 droplet cells and
318,061,656 corrected stored entries. The full-atlas checks and
global normalization still require Eye, Spleen and Vasculature.

## Eye microglial annotation review

The verified Figshare Eye file
`Eye_TSP1_30_version2d_10X_smartseq_scvi_Nov122024_updated.h5ad`
has publisher MD5 `2564899788688da63d8a4e560cf64df1` and
33,723 droplet cells on the 61,806-feature GENCODE v41 axis.
It has 107,119,118 corrected stored entries. Exact retinal labels
include `eye photoreceptor cell`, `mueller cell`,
`retina horizontal cell`, `retinal bipolar neuron`,
and `retinal ganglion cell`. [Figshare release](https://doi.org/10.6084/m9.figshare.27921984)

Reading only the source `obs` table showed 410 rows with
`CL:0000129`, all with ontology label `microglial cell`. This
includes 349 `10X_3Prime_v3.1` droplets and 61 Smart-seq2
cells. The 349 droplets have tissue `Eye` and the same free
annotation, `retina - microglia`. The droplet counts per
donor are 176, 97, 62 and 14. Among the 61 Smart-seq2 cells,
43 carry `retina - microglia`, 13 carry `microglial cell`,
and five carry `lacrimal gland functional unit cell` as their
free annotations.

The droplet `anatomical_position` values are `NA` (111),
`LacrimalGland` (71), `Eyelid` (56), `Anterior` (26),
`CorneaEtc` (24), `NeuroretinaEtc` (22), `Posterior` (20),
`ScleraEtc` (16), and `Orbital` (3). For comparison, the
1,496 `eye photoreceptor cell` droplets have position `NA`
(691), `Posterior` (468) or `NeuroretinaEtc` (337). The
diffuse microglial provenance and the brief's stated absence
of microglia require scientific review. Counts describe the
consortium annotations before cell QC. Production labels,
sample eligibility and the frozen protocol remain unchanged.
[Aggregate metadata QC](../results/core/qc/eye_microglia_annotation.json)

The approved follow-up audited 15 uniquely mapped markers in six Eye
populations. Of 349 ocular microglial droplets, 331 passed the
production mitochondrial and library-size checks. Retained donor
counts were 10, 97, 58 and 166 for TSP3, TSP5, TSP15 and TSP21.
Of the retained cells, 107 have site `NA`, 21 `NeuroretinaEtc`
and 20 `Posterior`. The two latter positions come from different
donors. Site and donor are confounded in this group.

Among the 331 droplets, C1QA was detected in 304 (91.8%),
P2RY12 in 110 (33.2%) and TMEM119 in 35 (10.6%). Among 131 Eye
macrophages, the same markers were detected in 124 (94.7%),
41 (31.3%) and two (1.5%). These descriptive counts show shared
myeloid expression and heterogeneous detection of canonical markers.
They leave anatomical provenance unresolved. [Marker results](../results/core/qc/eye_microglia_markers.tsv) ·
[Donor/site counts](../results/core/qc/eye_microglia_donor_site.tsv) ·
[Protocol clarification](OCULAR_MICROGLIA_PROTOCOL.md)

## Complete atlas acquisition

All 28 H5AD payloads and both annotation inputs passed publisher
MD5 checks. The complete atlas inventory has 1,136,218 cells,
including exactly 1,093,048 droplet cells, and 3,538,325,459
corrected stored entries across tissue files. The corrected
entry count exceeds the 32-bit sparse index limit. Every file
uses the same 61,806-feature GENCODE v41 axis.

The droplet assay labels are `10X_3Prime_v3.1` and
`10X_5Prime_v2`. Smart-seq entries use `SS2` or `SS3`.
Ovary reports `SS3` with method `smartseq`. The full-atlas
configuration lists both non-droplet labels so verification
can check the exact observed assay set.
The exact positive-control labels are `type b pancreatic cell`
in Pancreas and `hepatocyte` in Liver. `microglial cell`
appears among droplet metadata only in Eye. Spleen contributes
67,601 droplets and 204,530,275 corrected stored entries.
Vasculature contributes 40,592 droplets and 170,919,446
corrected stored entries.

The acquisition-only watcher ran the metadata inspection with
`--partial` and inventoried all 28 tissue files. The production
atlas hold remains in effect pending the Eye annotation decision.

### Production normalization

Following approval, production input verification passed for all 28
tissues. Cell QC retained 970,711 of 1,093,048 droplets. The global
normalization target was 7,716 corrected counts, the median among
eligible cells. The merged cube contains 2,606 base groups and all
61,806 feature rows. Production Eye QC independently agrees with the
marker audit's 331 eligible ocular-labelled droplets. The G1 draw
contains 20,000 cells across all 28 tissues before group eligibility.
Both streaming passes recorded per-tissue benchmarks. The peak
single-job resident memory was 4,774 MB in cell QC and 5,240 MB in
tissue statistics.

### Production G1 comparison

After the sample's donor and group-size filtering, the comparison
covered 19,193 cells, 19,267 genes and 71 cell types. Identical axes
and masks and a maximum absolute difference of `5.55e-16` met their
criteria. Three cell types missed the Spearman cutoff. The separate
scran comparison had a median Spearman of 0.99714 across 71 shared
groups. The scran computation completed despite the known R warning.
The rank failure stopped production G1.
[Rank diagnostic and stop condition](QUESTIONS.md#production-g1-stopped-on-normal-tail-rank-ties)

### G1 precision audit

The verified tissue NPZ arrays and merged Zarr use float64 sums,
squared sums and detection counts. The streaming comparison Parquet
stores doubles, and R's reference TSV contains 875 positive subnormal
scores read into float64. Matrix Market export uses 17 digits. No
probability clipping, flooring or dtype downcast occurs in the
specificity path. The observed zeros originate in SciPy 1.17.1
`ndtr` for sufficiently negative finite scores, before the
detection fraction and across-group normalization. The repair
reevaluates CDF zeros at finite arguments using `exp(log_ndtr(z))`.
Ordinary probabilities, exact zeros from non-detection or negative
infinity, and values too small for float64 retain their existing
semantics. The G1 TSV parser uses round-trip float conversion.
[SciPy log-CDF reference](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.log_ndtr.html)

### G1 precision rerun and full specificity QC

The rerun reused all 28 tissue statistics, the cube and the global
normalization target. The corrected streaming Parquet retained 875
positive subnormal scores, matching R, with identical exact-zero
locations. The production check passed across 19,267 genes and all 71
cell types. The minimum Spearman was 0.9999999999999998 and maximum
absolute difference was `5.55e-16`. The median scran sensitivity
Spearman was 0.99714. [Production G1 result](../results/core/qc/g1_passed.json)

Full specificity applied the frozen group and gene filters after G1.
Each variant exceeded the separate 10% atlas gene-loss limit.
The tiered counts and downstream hold are in the
[stop record](QUESTIONS.md#production-atlas-gene-loss-stop).

### Atlas attrition audit inputs

The merged statistic arrays `S1`, `S2` and `NZ` use the same 2,606
group rows and 61,806 versioned Ensembl features as the group and gene
Parquet files in the cube. The verified atlas annotation supplies
`gene_type`, `chromosome`, `protein_coding_autosomal` and `entrez`.
The HGNC TSV identifies source pairs with `ensembl_gene_id` and
`entrez_id`. Its ambiguous pairs were excluded in both directions
when the annotations were built.

The cube group table uses `Testis` and the droplet labels
`10X_3Prime_v3.1` and `10X_5Prime_v2`. Verified atlas obs metadata
identifies 24 donors. The cube has 23 donors with eligible droplets.
TSP13 contributed 461 SS2 Bone Marrow cells and zero droplet cells,
so its leave-one-out variant is a no-op. For the audit, resolve the
lowercase configured testis exclusion against the verified spelling and take the 3′
assay from the verified droplet assay labels.

The seismic archive contains
`all_data/processed_gwas/brain_gwas/zscore/PD.genes.out` and a separate
Kunkle 2019 AD table. The seismic paper cites Nalls 2019 and acknowledges
access to the 23andMe PD summary statistics. The public GCST009325 file
excludes that contribution, and the Bellenguez AD release differs from
Kunkle. These archived tables therefore give cross-input comparisons.
They cannot establish exact-release MAGMA concordance.
[seismic methods and acknowledgments](https://pmc.ncbi.nlm.nih.gov/articles/PMC12488993/)
The archived PD file has `GENE` and `ZSTAT` columns and gene-level
sample sizes that differ from the primary public release's per-variant N.

### PD cross-input MAGMA comparison

On the 18,223 shared Entrez genes, the public-cohort PD z-scores and
the seismic archive's PD z-scores had Pearson r = 0.93765. The
public-cohort run scored 18,246 genes, and the archive scored 18,508.
The comparison falls below the 0.95 reference target for exact-input
reproduction. The inputs differ in cohort coverage, MAGMA version,
and the approved common-variant eligibility rule. The contribution
of each difference to the correlation was not isolated.
[seismic methods and acknowledgments](https://pmc.ncbi.nlm.nih.gov/articles/PMC12488993/)

### Completed independent MAGMA gene QC

MAGMA v1.10 scored 18,201 genes for Bellenguez AD, 18,246 for public
Nalls PD and 18,047 for European van Rheenen ALS. The preflight counts
of gene windows with common SNPs agreed with final scored gene counts.
Among the five lowest gene-level p-values were PVRL2, BIN1 and CR1
for AD, SNCA, NSF and GAK for PD, and MOB3B, SCFD1 and C9orf72 for ALS.
The symbols are those from the MAGMA gene-location file. These are
descriptive gene-model checks. The independent run finished in
26 minutes 52 seconds on the existing pinned Python environment.
[QC counts](../results/core/qc/independent_magma.tsv)

### Disease association API and MAGMA gene-property syntax

The pinned seismicGWAS linear routine returns cell-type p-values and BH
FDR, without coefficients. The gated Track A report supplements these
with coefficients, standard errors and R² from base R's OLS on the same
complete rows and checks agreement of the one-sided p-values.
`find_inf_genes` returns signed slope DFBETAS and the package's positive
threshold flag. The local R environment contains `clusterProfiler` and
`org.Hs.eg.db` for GO biological process analyses.

The local MAGMA v1.10 manual specifies a header and one Entrez ID
column in a gene-covariate file (p. 19). Genes absent from the covariate
file are excluded by default. Pages 20–21 specify
`--model direction-covar=greater condition-hide=mean_log_expr`, which
tests positive gene-property slopes and adjusts for the mean-expression
covariate without returning its own test row. Stable cell-type column
identifiers will be joined back to the original labels.
[MAGMA v1.10 manual](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)

### Production robustness checks

The vectorized fit matched all 441 primary slopes within
`1.25e-14`, all associated p-values within `6.78e-15`, and the
compared DFBETAS within `4.0e-15`. All influence flags matched.
The sensitivity data contain 16,098 tests in 103 BH families.
Independent BH recomputation, association key uniqueness, 24 donor
omissions, the TSP13 no-op, and the chromosome-shift p-value
resolution were checked. Each MAGMA gene-property run tested the
147 declared cell types using the 14,857 common genes. MAGMA retained
its internal Z-score and covariate truncation defaults.
[Track A–B verification](../results/core/qc/track_b_equivalence.json)

## Extension restart at `bacbe4a`

The interrupted extension had completed MAGMA gene and gene-property scoring,
the endpoint coverage gates, Track A, Track A–B equivalence, and Spearman for
LBD, FTD, and HD. The subsequent robustness jobs failed before writing their
tables. The MAGMA gene tables use `GENE`, `CHR`, `START`, and `STOP`, while the
specificity tables index the same gene IDs by `entrez`. Selecting MAGMA rows in
specificity order leaves the selected index without the `GENE` name required
by the diagnostic sort. The extension explicitly names that axis before
sorting by chromosome, start, and gene ID.

The Track A association tables have blank influence summaries even where
the paired influence TSV contains flagged genes. In the shared R wrapper,
the result's `label` column shadows the loop variable of the same name in
the update expression. The extension collector reads the saved influence
TSVs by endpoint and variant to populate the summary fields without refitting.

## Scientific-enhancement design inspection

The separate design branch inspected the six MAGMA gene and correlation
outputs, the primary cell-type and donor axes, the two control inputs, and
the pinned EUR GRCh37 LD block catalog. The inventory records the file
schemas, observed block and donor support, and the implementation checks
pending for each proposed model. No enhancement fits were run.
[Design asset review](../extensions/donor-balance-and-ld-blocks/FEASIBILITY.md)

The primary attrition Parquet contains `entrez` and `variant`. The frozen
extension crosswalk `data/gwas-extension/atlas/full_map.tsv` supplies the
unique `ensembl_id` associated with each eligible `entrez`. Its digest is
verified against the frozen admission manifest. The enhancement uses the
crosswalk to find cube rows without changing the mapped primary gene set.

## Post-release enhancement evidence audit

The separate audit branch consumes the frozen enhancement's LD Parquet
partitions and TSS ledgers, the 36 directed MAGMA results and raw covariate
tables, and the donor-balanced output for each endpoint. The raw
conditional matrices have `GENE`, `target_spec`, `comparator_spec`, and
`mean_log_expr` columns. The audit links these outputs to the 147 frozen
labels per endpoint and checks the donor crosswalk against cube annotations.
The two archived Snakemake transcripts supply the job-level gate order.
[Audit report and field definitions](../results/extensions/donor-balance-and-ld-blocks-audit/AUDIT.md)

## Central–peripheral design inspection

The separate central–peripheral branch inspected the HPA v26.0 48-label
aggregate brain table, the exact HPA label file and the six frozen MAGMA
axes. The HPA expression header is `Gene`, `Gene name`, `Cell type`,
and `nCPM`. The complete HPA grid contains 939,840 rows. The stable
Ensembl join yields 14,746 jointly scored genes. Intake checked the
workspace inputs without fitting associations. [Full HPA intake audit](../extensions/brain-vs-body-hpa/INSPECTION.md)

## Research software audit of backed atlas reads

The reference Python environment pins AnnData 0.12.19. In its
`anndata/_core/sparse_dataset.py`, backed CSR integer row arrays pass
through `get_compressed_vectors`, which reads each row's HDF5 data and
index slices. A full-length Boolean row mask goes through
`subset_by_major_axis_mask`. The library chooses compressed slices for
sufficiently long contiguous runs and falls back to per-row reads for
scattered selections.

The `library_sizes` and `tissue_stats` callers pass ascending, unique
integer positions. The Eye audit and input inspection also draw ordered
rows. A Boolean mask encodes the same rows in the same order for those
callers. Other row selections must retain their original indexing behavior.
Both Pancreas (Figshare 50851329) and Lung (50851323) matched their manifest
MD5 values before benchmarking. The former is all droplet and the latter
contains both droplet and other assays.

The saved atlas inspection JSON records all 28 `decontXcounts` layers as
`csr_matrix` with signed `int32` values. Integer storage guarantees
integral, finite values before conversion to float64. The reader still
checks for negative counts and retains the full validation for
floating-point layers.

G1 preparation writes the count and log-expression matrices with SciPy
`mmwrite`, precision 17, into Python gzip streams. The package rule
reads both through `gzfile` and `Matrix::readMM`; gzip member hashes are
outside its input contract. The original Python wrapper used the
`gzip.open` default compression level of 9.

The clean Conda replay exposed an import failure in `inspect_inputs.py`
and `prepare_zenodo_controls.py`. Snakemake 9.27.2 removes inherited
`PYTHONPATH` for Conda jobs in `snakemake/shell.py`. It applies the
workflow shell prefix inside the activated Conda command. The root
workflow can therefore expose its own source directory inside each
job without disabling the isolation of inherited search paths.

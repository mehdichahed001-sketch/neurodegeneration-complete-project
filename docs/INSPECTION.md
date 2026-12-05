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

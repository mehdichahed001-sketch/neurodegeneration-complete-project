# Central–peripheral input audit

The HPA v26.0 catalogue and the 48-cell-type endpoint were inspected on 7 December 2026 local time. The public downloads succeeded. The v25.1 archive advertises the older 34-cluster-type table and was not used. The v26 download redirect leads to the canonical endpoint. The SHA-256 values pin the acquired files even if the canonical endpoint later changes. [HPA v26.0 download catalogue](https://www.proteinatlas.org/about/download#single_nuclei_brain) · [Exact HPA table and label descriptions](https://www.proteinatlas.org/humanproteome/brain/cell%2Btype/data)

| Artifact | ZIP bytes | Exact member bytes | Observed ZIP SHA-256 |
| --- | ---: | ---: | --- |
| `rna_single_nuclei_cell_type.tsv.zip` | 5,246,206 | 46,044,282 | `e3b09b5d8feab271eb4e82489f6d20d91ef515295bdbdd6ebb33983a4784be1c` |
| `rna_single_nuclei_cell_type_cell_types.tsv.zip` | 758 | 1,835 | `cd481dc86dc055c6cc656ef643373369e6f1d5d0689c48acd1978200111c2796` |

Both ZIP integrity checks passed. The expression response advertised last modification 10 November 2026 at 18:27:14 GMT and ETag `"500cfe-65ff03a3b0480"`. The two member checksums and CRCs appear in [the machine-readable audit](intake.qc.json). The hashes are locally observed publisher-download fingerprints.

## HPA contents

The exact expression header is `Gene`, `Gene name`, `Cell type`, `nCPM`. There are 939,840 rows, forming a complete 19,580-by-48 grid. There are zero duplicate gene–cell-type keys, zero missing or nonfinite values, zero negative nCPM values, and one published symbol per stable gene ID. There are 172,775 explicit zeros and 1,309 genes with zero nCPM in all 48 labels. The observed range is 0 to 82,321.7 nCPM. The exact label header is `Cell type`, `Cell type class`. Its keys match the expression file. [Exact labels and coverage counts](hpa_labels.tsv)

The downloaded gene keys are unversioned stable Ensembl IDs. The expression table is a gene-by-label summary, measured in HPA-normalized counts per million. HPA reprocessed the adult human brain nuclei from Siletti et al., computed cluster-level protein-coding CPM and TMM normalization, and combined profiles by weighting by cell count within datasets and averaging across datasets. The table itself has no donor, brain-region, nucleus, or cluster identifier for each gene–label value, and contains no gene detection fractions or within-label variances. Both brain myeloid labels, `microglia` and `macrophages & monocytes`, are present. [HPA brain aggregation methods](https://www.proteinatlas.org/humanproteome/brain/cell%2Btype/method) · [Original adult brain atlas](https://doi.org/10.1126/science.add7046)

## Frozen score and atlas overlap

The three anchor primary axes contain 14,857 genes each. LBD and HD contain 14,891 each and FTD contains 14,915. All six share 14,785 approved TS2 genes. The pinned crosswalk maps these genes one to one to stable Ensembl IDs after version removal. HPA has complete profiles for 14,746. The other 39 exact keys are absent from HPA. All 14,746 have finite frozen MAGMA z-scores plus matching IDs in the six associated MAGMA v1.10 raw gene files. There are 77 all-zero HPA profiles in the shared axis. The largest planned reduction relative to an endpoint primary universe is 169 of 14,915 genes (1.13% for FTD). This is an eligibility intersection. It changes neither atlas release nor previously published trait-specific universe.

The TS2 group metadata reproduces all 147 primary per-label cell and donor counts. The retained groups comprise 954,287 cells from 23 distinct donors. The atlas cube and original primary group sidecar are read-only. The ID audit used the approved primary attrition ledger and crosswalk to verify strand-independent, exact gene identities. Marker checks verified symbol uniqueness and label presence at intake. Marker expression criteria remain to be tested after protocol freeze.

## Control files and readiness

| Control | Pinned source | IDs in shared universe | Future assay |
| --- | --- | ---: | --- |
| Archived schizophrenia | Zenodo record 15582078, member `all_data/processed_gwas/tm_gwas/zscore/Scz_new.genes.out` | 14,743 | HPA positive association benchmark |
| T2D | Original bundled and standardized `data/magma/T2D_bundled.z.tsv` | 14,183 | TS2 pancreatic beta-cell control |
| LDL | Original Zenodo and standardized `data/magma/LDL_zenodo.z.tsv` | 14,743 | TS2 hepatocyte control |

The authors' archived analysis code maps `Scz_new` to schizophrenia. The inspected member has 18,449 unique gene rows and columns `GENE CHR START STOP NSNPS NPARAM N ZSTAT P`. Its SHA-256 is `cfb22995bf3ae9fa178ec4fd4aadbf80d67c3b7042c35e62d2d931ad870b6273`. The underlying GWAS accession is unverified, so this is an explicitly archive-specific benchmark. No `.genes.raw` was identified for the three precomputed controls. Control models use the fixed OLS specification and are separate from disease MAGMA inference. [Authors' Zenodo archive](https://zenodo.org/records/15582078) · [Authors' trait-label code](https://github.com/ylaboratory/seismic-analysis/blob/6be1c7b7f7954a43058bc4f08ba0bb31179b492d/src/extra/spearman_analysis.R)

No required input is currently missing. The next execution phase requires implementation of the isolated workflow, synthetic checks, the original MAGMA baseline replay, and the predeclared marker and association controls. The HPA table cannot support per-cell-variance, donor-balanced or donor-deletion analyses. [Frozen protocol](PROTOCOL.md)

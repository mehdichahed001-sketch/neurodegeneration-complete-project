# Scientific enhancement execution record

The authoritative run used the frozen design at `3cc9a8e` and implementation `c154ee8`. Snakemake finished all 40 jobs in 2 min 39 s wall time on the existing WSL2 host with six cores and a 15,000 MB scheduling limit. The donor atlas job used approximately 1,053 MB peak RSS over 23.82 s. [Results and figures](../../results/extensions/donor-balance-and-ld-blocks/REPORT.md) · [Run provenance](../../results/extensions/donor-balance-and-ld-blocks/qc/provenance.json)

## Run-specific validation

| Track | Evidence | Scope |
| --- | --- | --- |
| LD-block influence | All six frozen primary slope, SE, and p comparisons passed. Direct least-squares refits checked 18 endpoint-block selections across all 147 cell types, with maximum slope difference 6.22 × 10⁻¹⁵. | 1,348,431 gene-row deletion diagnostics, 40 absolute changes ≥1 frozen full-fit SE, zero unestimable. No significance family. |
| Conditional MAGMA | The two-condition synthetic check passed. All six intermediate-monocyte baselines reproduced the published MAGMA values to the printed precision. | All 36 directed contrasts estimated. Two AD results met the fixed family threshold. |
| Donor-balanced seismic | The cell-weighted specificity reconstruction and the direct paired-donor reference both matched exactly on the mapped atlas. The cell-weighted OLS slopes differed by at most 1.49 × 10⁻¹² from the original results. Both prespecified positive controls passed. | 15,095 mapped atlas genes, 147 labels, 23 donors and 924 paired donor-label comparisons. Six separate disease families, each with 147 estimable tests. |

The provisional run exposed two execution issues. LD selection treated a Python set as a scalar and skipped occupied validation blocks. The output audit caught this before publication, and the corrected run explicitly refitted every selected cell-type slope. The donor atlas job encountered the Entrez-only attrition schema and stopped before specificity or controls. The repaired job joined through the pinned Ensembl crosswalk. No model, hypothesis, FDR rule, or published release output changed.

## Reading the follow-up results

In conditional MAGMA, AD intermediate monocytes given macrophages had q = 0.04918. AD monocytes given myeloid dendritic cells had q = 0.004494. These are positive partial associations on the same GWAS. They provide neither a direct test of the difference between cell types nor independent replication.

Donor-balanced seismic found 21 cell-type associations for AD and one for HD. PD, ALS, LBD and FTD had no discoveries in their respective donor-balanced families. HD type I pneumocytes retained endpoint-specific significance (q = 0.04398, four paired donors). In the LD diagnostic the largest HD type I pneumocyte change was 0.82 frozen full-fit SE in GRCh37 chr19:49,282,227–51,532,567. This describes sensitivity to deleting a set of gene rows. The frozen HD LD-aware complement and its interpretation are unchanged. TS2 has no brain or spinal cord.

## Verify the run

From the repository root with both pinned runtime environments on `PATH` and the source paths from [RUN.md](RUN.md):

```bash
python -m pytest -q tests exploratory/gwas-extension/test_release.py \
  exploratory/scientific-enhancement/test_enhancement.py \
  exploratory/scientific-enhancement/validation/test_enhancement_release.py
sha256sum -c results/scientific-enhancement/checksums.sha256
```

The output tests verify the full LD deletion census, the raw MAGMA rows and 36-slot BH adjustment, both donor control families, all six disease families, and input and output digests. The local results archive includes the complete Parquet matrices, raw conditional MAGMA artifacts, benchmark tables and run logs. The large matrices are retained as workspace deliverables. The original consortium payloads and binary dependencies remain in their original locations.

# Myeloid expression across brain and body atlases

Genes with stronger Alzheimer’s disease associations had higher expression in two brain myeloid profiles and two peripheral myeloid profiles. Both atlases were tested against the same GWAS, so agreement across tissues still requires replication in an independent genetic cohort.

![Figure 1. Expression enrichment for Alzheimer’s disease (AD). Each point is the native MAGMA slope, with a pointwise approximate 95% confidence interval (β ± 1.96 SE). Each panel has its own horizontal scale. All eight displayed tests passed the FDR threshold in their respective families.](figures/fig2_ad_myeloid.png)

Figure 1. Expression enrichment for Alzheimer’s disease (AD). Each point is the native MAGMA slope, with a pointwise approximate 95% confidence interval (β ± 1.96 SE). Each panel has its own horizontal scale. All eight displayed tests passed the FDR threshold in their respective families.

### What the two atlases measure

The Human Protein Atlas (HPA) summarizes expression across brain datasets and regions. Tabula Sapiens 2.0 (TS2) contributes mean per-cell log expression for body and ocular tissues. Each model uses the same AD gene scores and adjusts for mean expression within its own atlas. The left column uses centered log expression and the right uses centered fractional ranks.

The two cell labels per atlas were selected to examine a myeloid hypothesis. Positive slopes in both panels support follow-up on shared genes. The slope magnitudes depend on the expression scales and the sampled cell populations.

## Endpoints, genes and tests

The original study examined susceptibility to Alzheimer’s disease (AD), Parkinson’s disease (PD) and amyotrophic lateral sclerosis (ALS). After those results were available, the exploration added Lewy body dementia (LBD), sporadic frontotemporal dementia (FTD) and a Huntington’s disease (HD) modifier. The HD phenotype is CAG-adjusted age at an estimated Total Functional Capacity score of 6 among HTT expansion carriers.

| Endpoint | GWAS accession | Study cohort |
| --- | --- | --- |
| AD | GCST90027158 | 39,106 cases / 401,577 controls + 46,828 proxies |
| PD | GCST009325 | 15,056 cases / 449,056 controls + 18,618 proxies |
| ALS | GCST90027164 | 27,205 cases / 110,881 controls |
| LBD | GCST90001390 | Nominal N 6,618 |
| FTD | 10.5522/04/25600692.v1 | Nominal N 14,989 |
| HD modifier | GCST90565350 | Nominal N 11,185 |

The three primary analyses used 14,857 gene scores. The extension retained 14,891 each for LBD and HD, and 14,915 for FTD. Of 24 released TS2 donors, 23 contributed 954,287 cells to the 147 primary groups. The HPA comparison used 48 brain expression profiles and 14,746 genes shared with TS2.

The primary TS2 analysis regressed MAGMA gene scores on single-cell expression specificity. Sensitivities gave donors equal weight or used an LD-aware MAGMA regression with mean expression as a covariate. The aggregate-expression comparisons used gene expression centered across labels within each atlas and repeated the test with centered fractional ranks.

Streamed specificity agreed with the seismic package across 71 tested labels (maximum absolute difference 5.55e-16). The expected pancreatic β-cell association for type 2 diabetes (q = 0.00012) and hepatocyte association for LDL cholesterol (q = 1.3e-05) both passed.

Benjamini–Hochberg adjustment was applied within each original test family. The pooled extension check includes all 441 primary cell-type tests across the three additional endpoints. HPA and TS2 aggregate-expression tests were adjusted separately for each atlas, phenotype and expression transformation.

## How stable is the myeloid association?

Intermediate monocytes led the primary TS2 analysis (β = 6.950, SE = 0.805, q = 5.03e-16, R² = 0.0050). Specificity explained about 0.5% of variation in gene-level scores. Of 18 AD discoveries, 15 also passed LD-aware MAGMA and 17 passed donor-balanced seismic. All 18 persisted after exclusion of the APOE region.

16 remained significant in all 23 informative donor omissions. TSP13 contributed no eligible cells. For intermediate monocytes, the largest single-block deletion removed 37 chromosome 19 genes outside the APOE region and shifted the slope by 1.03 full-model SEs.

![Figure 2. Discoveries / cell types tested at q < 0.05 within each endpoint and model. The rule divides the original three endpoints from the three extension endpoints. Test families contain 48 HPA profiles or 147 TS2 labels. For PD, 15 TS2 labels passed in the centered model and zero passed in the rank model. Across the pooled 441 extension tests there were zero discoveries.](figures/fig1_endpoint_discoveries.png)

Figure 2. Discoveries / cell types tested at q < 0.05 within each endpoint and model. The rule divides the original three endpoints from the three extension endpoints. Test families contain 48 HPA profiles or 147 TS2 labels. For PD, 15 TS2 labels passed in the centered model and zero passed in the rank model. Across the pooled 441 extension tests there were zero discoveries.

3 HPA labels and 12 TS2 labels passed under both aggregate expression transformations. In 36 conditional MAGMA contrasts, intermediate monocyte given macrophage had q = 0.0492 (reciprocal q = 0.450). Monocyte given myeloid dendritic cell had q = 0.0045 (reciprocal q = 0.703). These overlapping expression profiles make attribution to a single myeloid cell type uncertain.

## PD depends on expression scaling

PD had 0 primary TS2 discoveries. The centered TS2 aggregate-expression model yielded 15, including retinal blood vessel endothelial cells. All 15 retained a positive slope after rank transformation, but none passed FDR. Both HPA models yielded zero discoveries.

![Figure 3. Left, adjusted p-values for the exploratory HD modifier association with type I pneumocytes. The dashed line marks q = 0.05. Right, standardized aggregate-expression slopes for the 15 PD labels selected in the centered TS2 model. Rank-model estimates are shown for those same labels.](figures/fig3_model_sensitivity.png)

Figure 3. Left, adjusted p-values for the exploratory HD modifier association with type I pneumocytes. The dashed line marks q = 0.05. Right, standardized aggregate-expression slopes for the 15 PD labels selected in the centered TS2 model. Rank-model estimates are shown for those same labels.

The pooled extension yielded zero discoveries for LBD, FTD or the HD modifier. The leading HD type I pneumocyte had q = 0.101 across 441 tests, q = 0.0337 within HD and q = 0.585 in the LD-aware model. Its within-HD association persisted after excluding the HTT region (q = 0.0410). The phenotype measures timing of decline in carriers.

TS2 lacks brain and spinal cord tissue. The public PD GWAS excludes 23andMe, AD and PD include proxy cases, and the HPA brain expression panel lacks donor-resolved specificity. These limits matter when comparing endpoints and atlases.

A plasma-protein follow-up screened 512 candidate–source pairs. None qualified for a colocalization fit.

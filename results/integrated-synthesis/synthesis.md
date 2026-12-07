# Cell-type evidence across six neurodegeneration endpoints

Alzheimer’s disease had the strongest evidence across the frozen analyses. Brain myeloid and body or ocular myeloid profiles both carried gene-level association. Parkinson’s disease and the Huntington’s disease clinical modifier showed model-dependent results. Molecular follow-up ended at the eligibility gates.

![Figure 1. Number of cell labels with q < 0.05 in each displayed family. The family sizes above the columns apply separately to each endpoint. The first three columns use TS2 single-cell specificity. The last four use aggregate expression properties. The colors describe counts, and each count retains its original testing family.](figures/fig1_endpoint_discoveries.png)

Figure 1. Number of cell labels with q < 0.05 in each displayed family. The family sizes above the columns apply separately to each endpoint. The first three columns use TS2 single-cell specificity. The last four use aggregate expression properties. The colors describe counts, and each count retains its original testing family.

### How to read the evidence

Robust refers to a pattern that recurs across the frozen specifications. Model-dependent findings cross the discovery threshold only under particular transformations, granularity, or adjustment. Null refers to a completed analysis with no discovery at its stated threshold. Unavailable evidence was held, lacked compatible inputs, or was outside the admitted scope.

The same GWAS-derived gene scores underlie the recurring findings. Recurrence across models and expression atlases measures sensitivity to analysis choices. Independent genetic replication remains open.

## Frozen inputs and tests

The endpoints are Alzheimer’s disease (AD), Parkinson’s disease (PD), amyotrophic lateral sclerosis (ALS), Lewy body dementia (LBD), sporadic frontotemporal dementia (FTD), and a Huntington’s disease (HD) clinical modifier. The first five are susceptibility endpoints. HD is CAG-adjusted age at algorithmically estimated TFC-6 among HTT expansion carriers.

| Endpoint | Frozen summary-statistic release | Cohort in the admitted file |
| --- | --- | --- |
| AD | GCST90027158 | 39,106 cases / 401,577 controls + 46,828 proxies |
| PD | GCST009325 | 15,056 cases / 449,056 controls + 18,618 proxies |
| ALS | GCST90027164 | 27,205 cases / 110,881 controls |
| LBD | GCST90001390 | Nominal N 6,618 |
| FTD | 10.5522/04/25600692.v1 | Nominal N 14,989 |
| HD modifier | GCST90565350 | Nominal N 11,185 |

Gene-level association used continuous MAGMA gene Z scores from the frozen EUR linkage disequilibrium (LD) model. The original primary universes contained 14,857 genes for AD, PD and ALS, 14,891 for LBD and HD, and 14,915 for FTD. TS2 contributed 954,287 retained droplet cells from 23 donors across 147 labels. The HPA brain panel contributed 48 integrated profiles. Aggregate models used 14,746 shared genes, including 77 complete observed-zero HPA profiles.

TS2 seismic used one-sided regression of gene Z on per-cell-derived specificity. Donor-balanced specificity weighted paired donor contrasts equally. The mean-adjusted MAGMA complement accounted for LD and mean expression. Aggregate-expression MAGMA centered each gene’s transformed expression across labels, or centered fractional midranks for sensitivity, and conditioned on atlas mean expression. HPA used log-transformed normalized expression. TS2 used the mean of library-normalized per-cell log expression.

G1 agreed across 71 labels to a maximum absolute specificity difference of 5.55e-16. Original G2 targets passed for T2D in β cells (q = 0.00012) and LDL in hepatocytes (q = 1.3e-05). The aggregate workflow passed the frozen marker checks, gene-score controls and MAGMA replay checks. The archived schizophrenia control’s exact upstream SNP file, accession and ancestry subset are unresolved. Its gene-score test checked expression orientation without an LD correlation file.

Benjamini–Hochberg correction retained the frozen families. The aggregate analysis completed 24 endpoint × atlas × transformation families with 2,340 effects. Circular-shift results remain diagnostic. The additional pooled primary adjustment applies to the extension endpoints alone.

## AD enrichment concentrates in myeloid profiles

Primary TS2 seismic found 18 discoveries. Of these, 15 also passed the mean-adjusted MAGMA family and 17 passed donor-balanced seismic. All 18 retained q < 0.05 after the frozen APOE-region exclusion. 16 passed in every one of the 24 scheduled donor omissions. The scheduled grid includes a no-op from a donor who did not contribute to the primary atlas.

Intermediate monocytes led the primary analysis (β = 6.950, SE = 0.805, p = 3.42e-18, q = 5.03e-16, R² = 0.0050). Its largest single-block deletion shifted β by 1.03 full-model SEs and removed 37 genes in a chromosome 19 block outside the frozen APOE region. Large fitted associations can remain sensitive to other local gene sets.

![Figure 2. Prespecified AD myeloid contexts in aggregate-expression MAGMA. Standardized coefficients are displayed on the same scale for readability. Filled markers indicate q < 0.05 in the relevant family. The panels compare expression contexts descriptively.](figures/fig2_ad_myeloid.png)

Figure 2. Prespecified AD myeloid contexts in aggregate-expression MAGMA. Standardized coefficients are displayed on the same scale for readability. Filled markers indicate q < 0.05 in the relevant family. The panels compare expression contexts descriptively.

3 HPA labels and 12 TS2 labels passed under both expression transformations within their own atlas. In the 36-contrast conditional MAGMA family, intermediate monocyte given macrophage had q = 0.0492 (reciprocal q = 0.450). Monocyte given myeloid dendritic cell had q = 0.0045 (reciprocal q = 0.703). The maximum raw variance inflation factor was 2.52. These are conditional contrasts among correlated profiles.

## PD and HD signals vary with specification

PD had 0 primary seismic discoveries and 0 in the original LD-aware complement. The TS2 centered aggregate family found 15, including retinal blood vessel endothelial cells. All 15 retained a positive coefficient under the rank transformation, where 0 passed FDR. Both HPA families had zero discoveries.

![Figure 3. A. HD type I pneumocyte q-values across frozen models and families. The dashed line marks 0.05. B. Centered and rank standardized coefficients for PD labels selected by the centered TS2 family. Each connected pair refers to one label. The rank comparisons are descriptive in this selected panel.](figures/fig3_model_sensitivity.png)

Figure 3. A. HD type I pneumocyte q-values across frozen models and families. The dashed line marks 0.05. B. Centered and rank standardized coefficients for PD labels selected by the centered TS2 family. Each connected pair refers to one label. The rank comparisons are descriptive in this selected panel.

The HD type I pneumocyte association passed in primary seismic (q = 0.0337), donor-balanced seismic (q = 0.0440) and after the HTT-region mask (q = 0.0410). It missed the pooled extension threshold (q = 0.101), mean-adjusted MAGMA (q = 0.585) and both TS2 aggregate thresholds. It passed in 21 of 24 scheduled omissions, or 20 of 23 after excluding the no-op. The narrower HTT TSS block deletion shifted β by 0.095 full-model SEs. NAPSA had the largest published DFBETAS (0.802) among genes in the most influential deleted block.

ALS, LBD and FTD had zero discoveries in primary seismic, donor-balanced seismic and the original mean-adjusted complement. LBD had 2 TS2 rank-only aggregate discoveries. Other frozen sensitivities also gave isolated findings, including ALS at fine granularity and FTD using Spearman. These results warrant a model-specific reading. TS2 lacks brain and spinal cord, and the HPA release lacked a verified spinal motor-neuron label.

## Eligibility gates prevented colocalization

The frozen AD registry selected 75 of 177 genes for follow-up. 11 were held by the complex-region exclusions and stayed outside retrieval. The remaining 64 genes entered the source-eligibility audit.

![Figure 4. The upper bar counts genes, and the lower bar counts candidate–source decisions for eligible genes. The bars have separate denominators. A held pair has a regional payload and unresolved eligibility criteria. Absent or disqualified inputs are counted as unavailable.](figures/fig4_molecular_coverage.png)

Figure 4. The upper bar counts genes, and the lower bar counts candidate–source decisions for eligible genes. The bars have separate denominators. A held pair has a regional payload and unresolved eligibility criteria. Absent or disqualified inputs are counted as unavailable.

ADAM10–Alasoo was the held pair. Preliminary harmonization produced 2,833 matched, frequency-compatible, LD-orientable variants. The published AD lead rs602602 was excluded by the frozen palindromic-allele rule. The final ancestry metadata assigned 83 of 84 donors to EUR. The AD nominal SNP sample-size screen found rs75277548 at N = 91,222 against a median of 487,511. The molecular lead inventory remained incomplete, and pair-specific signed LD and overlap were unresolved.

Assay metadata identified 14 UKB-PPP and 16 deCODE primary assay slots. Metadata review covered INTERVAL, Fenland and SCALLOP INF1. Their admission remained unapproved. The 0 production fits in the final audit mean molecular support for biomarker prioritization is unavailable. Ataxias and 5q SMA were also outside the admitted phenotype scope, independent of the molecular audit.

## What the released evidence can support

The AD results support enrichment in myeloid expression profiles across the sampled brain and body or ocular contexts. HPA microglia, HPA macrophages and monocytes, and TS2 body or ocular labels describe distinct expression contexts. The TS2 “microglial cell” annotation is ocular. The analysis does not establish cell-type causality, distinguish a shared from a cell-specific molecular mechanism, or establish plasma biomarker utility.

The HPA release combines brain datasets and regions into aggregate profiles with no per-cell detection fractions or donor-resolved variability for this analysis. TS2 and HPA expression summaries measure different quantities. Correlated labels, repeated use of GWAS scores, LD, restricted atlas coverage, cohort composition and unequal GWAS power limit both cross-atlas and cross-endpoint interpretation. Public PD statistics exclude 23andMe. AD and PD include proxy cases.

The release replay recalculates the report, figures and numerical checks from saved outputs. It includes 32,199 historical association rows across the original and extension files, all aggregate effects, and the 1,170-row evidence atlas (882 TS2 plus 288 HPA). Full p-values, adjusted values, coefficients and their model definitions remain in their native tables. The reproducibility archive includes the protocols, gates, provenance and complete Git history.

The numerical verifier independently recomputes the reported BH adjustments, reconciles aggregate effects with saved MAGMA output, and traces manuscript and figure values to frozen records. The replay starts from saved outputs. Full raw GWAS, expression atlas and genotype inputs are governed by their original access terms and are acquired separately for a raw-input replay.

### Release references

[Lai et al., seismic method and data archive](https://doi.org/10.1038/s41467-025-63753-z)

[Tabula Sapiens 2.0 atlas release](https://doi.org/10.6084/m9.figshare.27921984)

[Human Protein Atlas brain expression panel](https://www.proteinatlas.org/humanproteome/single+cell/brain)

[MAGMA documentation](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf)

The package index locates each frozen release, the cohort accessions, molecular decision rows and complete evidence tables.

# Audit of scientific enhancement `35ec08f`

The evidence matrix has 882 rows, one for each of 147 frozen primary cell types in each of six endpoints. It aligns frozen primary seismic, mean-expression-conditioned MAGMA, donor-balanced seismic, LD-block influence, and the conditional contrasts where planned. The audit preserves the source estimates, p-values and FDR families. Coefficient differences, raw covariate correlations and VIFs are descriptive checks. There is no composite score, combined significance claim or new significance test. [Evidence matrix](evidence_matrix.tsv) · [Audit QC](audit.qc.json)

## LD-block drivers

The largest absolute deletion effect for every endpoint and cell type appears in the matrix. The separate driver table contains all 40 rows meeting the frozen one-full-fit-SE flag and the rank-one plus fixed chr1, APOE and HTT blocks for the three prespecified cell comparisons, for 51 distinct rows. The gene table lists every gene removed in those rows and joins published primary DFBETAS where available. Blank DFBETAS indicate that no matching value was published. [Block effects](ld_drivers.tsv) · [Gene membership and published influence](ld_driver_genes.tsv)

| Prespecified result | Most influential GRCh37 block | Genes removed | Signed slope change / frozen SE | Leading published gene influence within block |
| --- | --- | ---: | ---: | --- |
| AD intermediate monocyte | chr19:54,602,362–55,728,080 | 37 | +1.027 | LILRA6, LILRA1, LILRB1, LILRB2, LILRA2 |
| LBD myeloid dendritic cell | chr19:9,238,393–11,284,028 | 50 | +0.194 | PDE4A, ICAM3, TYK2 |
| HD type I pneumocyte | chr19:49,282,227–51,532,567 | 74 | +0.820 | NAPSA, POLD1 |

Positive values mean the slope fell when the gene rows were removed. Coordinates are zero-based and half-open. NAPSA has the largest published DFBETAS among genes in the leading HD block (0.8024), followed by POLD1 (0.01886). Deleting the HTT TSS block removed nine genes and changed the HD type I pneumocyte slope by +0.0949 frozen SE. The broader frozen 26-gene HTT-region sensitivity is a separate analysis. The APOE TSS block changed the AD intermediate-monocyte slope by −0.0164 frozen SE.

The largest absolute shift in the full census was −3.278 frozen SE for LBD erythrocytes after deleting the chr16:60,054–1,207,206 block (46 genes). Large changes can occur for associations outside the primary discoveries. Block deletion removes gene rows with existing MAGMA scores and specificity. Gene membership and DFBETAS identify which observations contribute leverage and leave causal attribution unresolved. [Frozen enhancement results](../donor-balance-and-ld-blocks/REPORT.md) · [Frozen HD region sensitivity](../additional-gwas/extension_report.pdf)

## Reciprocal conditional contrasts and collinearity

The audit recovered all 36 directed tests and their reciprocal counterparts. It matched the covariate vectors and ordered gene IDs to the frozen property inputs, checked the raw MAGMA outputs, and independently reproduced the VIFs by regressing each raw covariate on the other two. Reciprocal fits exchanged target and comparator VIFs as expected. The maximum raw VIF was 2.523 for the FTD intermediate-monocyte/macrophage pair, below the frozen limit of 10. Target and comparator correlations ranged from 0.771 to 0.772 for intermediate monocytes and macrophages, 0.645 to 0.646 for myeloid dendritic cells and monocytes, and 0.458 to 0.459 for type I and II pneumocytes. These are correlations of the raw input vectors before MAGMA's internal transformations. [All directed contrasts and raw collinearity metrics](conditional_reciprocals.tsv)

| AD target given comparator | Mean-only β | Conditional β | Change | Conditional q |
| --- | ---: | ---: | ---: | ---: |
| Intermediate monocyte given macrophage | 4.0010 | 3.1783 | −0.8227 | 0.04919 |
| Macrophage given intermediate monocyte | 3.6680 | 1.1147 | −2.5533 | 0.4503 |
| Myeloid dendritic cell given monocyte | 2.8555 | 0.08449 | −2.7710 | 0.7035 |
| Monocyte given myeloid dendritic cell | 3.9630 | 3.9052 | −0.0578 | 0.004494 |

Each direction tests for a positive partial association on the same study data. The asymmetric q-values do not provide a test of the difference between the two coefficients. For HD, type I pneumocytes had conditional q = 0.4503 given type II pneumocytes and the reciprocal had q = 0.3855. The 36-slot FDR is the existing conditional family and the mean-only q-values retain their original families.

## Donor-balanced overlap and coefficient changes

| Endpoint | Frozen primary hits | Donor-balanced hits | Shared | Primary only | Donor only |
| --- | ---: | ---: | ---: | ---: | ---: |
| AD | 18 | 21 | 17 | 1 | 4 |
| PD | 0 | 0 | 0 | 0 | 0 |
| ALS | 0 | 0 | 0 | 0 | 0 |
| LBD | 0 | 0 | 0 | 0 | 0 |
| FTD | 0 | 0 | 0 | 0 | 0 |
| HD | 1 | 1 | 1 | 0 | 0 |

The four AD donor-only findings were granulocytes, plasmacytoid dendritic cells, CD8-positive alpha-beta thymocytes, and thymocytes. The AD CD4-positive alpha-beta thymocyte label was primary-only. AD intermediate monocytes moved from β 6.950 to 6.211 (Δ −0.738). LBD myeloid dendritic cells moved from 2.121 to 2.227 (Δ +0.106) and remained outside FDR <0.05. HD type I pneumocytes moved from 2.019 to 2.353 (Δ +0.334) with donor-balanced q = 0.04398 and four paired donors. The donor-balanced score changes the predictor itself. These signed slope differences describe model sensitivity and have no associated p-value or confidence interval. [Overlap census](donor_overlap.tsv) · [Union of discoveries and coefficient changes](donor_discovery_union.tsv)

## Gate-fix chronology and donor crosswalk

The provisional run started on 6 December 2026 at 23:53:37 local time (+01:00). Its LD gate skipped occupied selections because NumPy treated a Python set as a scalar. Commit `02f778b` at 23:55:47 corrected selection and added a publication guard. The provisional publication step started at 23:56:08 and failed on that guard. The gate issue means provisional LD results preceded successful numerical validation. The release uses the corrected run.

The donor fix `c154ee8` followed at 23:56:21. The original implementation requested an `ensembl_id` column from a Parquet containing only `entrez` and `variant`. The corrected code selects the primary Entrez rows and joins to the checksum-pinned extension Ensembl crosswalk. The audit confirmed all 15,095 one-to-one matches independently against the cube gene annotations and donor matrix. It also reaggregated all 924 donor–label pairs from the frozen primary cells and reconciled 954,287 cells from 23 donors across 147 labels. The provisional per-job QC JSONs were superseded by the corrected run. The saved schema, historical code and protected transcripts document the sequence.

The corrected run started at 23:56:26. Each of the six LD gate jobs finished before the corresponding deletion job. The synthetic MAGMA check finished before the six baseline checks, and each baseline finished before its endpoint's conditional fits. Donor atlas validation finished at 23:58:48. Both donor controls passed by 23:58:49 and the donor fit steps followed in log order. Corrected publication finished at 23:59:03. The authoritative LD logs record 18 direct block refits across 147 labels with a maximum difference of 6.22 × 10⁻¹⁵. [Job chronology with log lines](gate_chronology.tsv) · [Audit QC](audit.qc.json)

## Matrix columns and verification

- `primary_*` and `extension_pooled_primary_q` retain the released one-sided primary OLS estimates and existing FDRs. The pooled field applies to the three extension endpoints. `lodo_*` reports the frozen donor-omission summaries where the primary release reported a hit.
- `donor_*` reports the paired-donor cell counts and existing donor-balanced fits. `donor_minus_primary_*` is arithmetic subtraction. `donor_discovery_overlap` uses each model's original FDR <0.05 decision.
- `gp_*` holds the original mean-expression-conditioned MAGMA fit. `conditional_*` is populated for the 36 planned directions. The other 846 rows have status `not_planned` and missing conditional estimates. The reciprocal table contains all raw pairwise correlations, VIFs and directions.
- `ld_top_*` reports the largest absolute frozen deletion contrast for a row. `ld_occupied_blocks`, `ld_flagged_blocks`, `ld_sign_changes` and `ld_estimable_blocks` summarize each complete block census. This diagnostic has no p or q field.

The build verified the frozen commit and design objects, all four input and output ledgers, the enhancement archive, the original code hashes, and the saved chronology transcripts. It writes only audit outputs. [Audit calculation](../../../extensions/donor-balance-and-ld-blocks/audit/build_evidence.py) · [Audit output hashes](checksums.sha256)

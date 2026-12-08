# Audit of extension `fc3de24`

The annotated tag `extension-fc3de24` points to `fc3de2484842da2ec26f2fd350a55c81d98bf9b9`. The original AD, PD and ALS release is `2e882f1f4072cb839326e4d443b41cbbc8999097`. This audit accompanies the unchanged extension PDF, association tables, and MAGMA outputs. The checks replay calculations on saved aggregate inputs. They do not rerun recruitment, atlas preprocessing, or MAGMA scoring.

## Corrections and qualifications for the frozen report

| Frozen report wording or field | Audit finding |
| --- | --- |
| Primary atlas groups from 24 donors | **23 donors contributed the 954,287 primary cells.** The full release has 24 donors. TSP13 contributed only Smart-seq cells and its omission reproduced the primary droplet analysis. The atlas cube's aggregate counts independently recover the 23 contributing donors and 147 retained primary groups. |
| HD age at estimated TFC-6, standardized for sex | The endpoint is a CAG-adjusted age at **algorithmically estimated** TFC-6 in European ancestry expansion carriers. The study standardized age-landmark predictions within CAG, sex, and education strata. This is one clinical modifier phenotype. The GWAS also released motor-onset and somatic expansion endpoints under other accessions. |
| HD retained significance in 21 of 24 omissions | Correct for the frozen set of 24 runs. The result is **20 of 23** after omitting the TSP13 no-op from the denominator and **3 of 4** among omissions of donors who actually supplied type I pneumocytes. These are descriptive views of the same fixed runs. |
| Each row retains provenance | All extension rows carry the configuration SHA-256, the admission-manifest SHA-256, and the run-initialization commit. The **441 Spearman rows lack a UTC value** in each release. The surviving UTC value on extension rows is the time of provenance capture, which preceded the robustness repair. Original table fields are preserved. |
| G2 FDRs of 0.000120 and 0.0000131 | Recomputed from the full control association TSV across 147 tests per control. The gate JSON rounds the T2D value to 0.0001 and the LDL value to zero. Use the TSV for exact FDRs and the JSON for the gate decision. |

The reported LBD and FTD cohorts match the published discovery studies and the pinned releases. Their nominal sample sizes are 6,618 and 14,989. HD uses 11,185. These constants recur in the MAGMA gene tables. Each extension release omits per-SNP N. The FTD discovery deposit also omits study frequencies and INFO, so the approved amendment accepts the study's upstream MAF filter for the exact checksummed file. LBD and HD retained 96.79% and 97.36% of eligible original variants through matching. FTD retained 99.03% of its eligible released variants. Participants shared across studies have not been quantified. Ataxia and 5q SMA remained held and contributed zero tests. [LBD study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7946812/) · [FTD study](https://doi.org/10.1016/j.ajhg.2024.05.017) · [FTD discovery deposit](https://doi.org/10.5522/04/25600692.v1) · [HD study, Clinical GWAS and Extended Data Fig. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13132264/)

The anchored atlas inventory records 1,093,048 droplet cells across 28 tissues and two droplet chemistries. Corrected-library and mitochondrial QC retained 970,711. The pinned normalization target is 7,716 counts. The two-donor and 20-cell thresholds, ≥10 detected-cell filter, and ≥0.01 unweighted mean of retained group means are consistent with the anchored workflow. The G1 pass records a maximum difference of 5.55 × 10⁻¹⁶ on the final comparison with 19,267 genes and 71 labels. The seed draw comprised 20,000 cells before group eligibility. The anchored historical G1 rank-tie failure and its resolution remain part of the record. The Eye audit supports retaining the consortium's ocular microglial label with mixed site provenance. TS2 has no brain or spinal cord samples.

The SNP gate is 20% technical loss. The technical gene-loss gate is 10% at the approved stages and denominators. All 29 extension variant-specific gene coverage checks per endpoint and the check against the 14,857-gene anchor universe passed in the saved ledgers. The primary coverage denominators are 15,095 uniquely mapped eligible genes for each extension endpoint. The three available primary scores number 14,891 for LBD, 14,915 for FTD, and 14,891 for HD. Each endpoint's Track A–B slope delta was below 1.4 × 10⁻¹⁴. The check reconciled the 8, 10 and 30 descriptive Bonferroni gene rows, respectively, against the matching MAGMA p-values and 0.05 divided by each endpoint's primary gene count.

## Testing families and claim checks

The independent BH calculation reproduced the saved results across both releases. The audit covers 32,199 association rows, 213 family records (including complements and diagnostics), and six one-sided MAGMA property runs with 147 properties each. All planned association rows in the frozen tables have a p-value.

- Each endpoint controls its primary BH family across 147 cell types. The extension alone has a separate, secondary BH calculation across 441 primary tests. None of those 441 tests passed FDR <0.05. No combined six-phenotype FDR was calculated.
- Every sensitivity is adjusted within endpoint × variant × analysis. LBD has 0 primary hits, 2 after APOE exclusion, 31 in the fine grouping and 9 in the Spearman family. Its cited three leading primary FDRs all equal 0.05320846. Langerhans cells and myeloid dendritic cells are the first two LBD MAGMA properties by p-value and tie at FDR 0.13780515.
- FTD has 0 primary OLS hits, 0 throughout its OLS sensitivities, and 31 Spearman hits. Its chromosome 17 mask uses GRCh37 chr17:43–46 Mb. The FTD rank-test signal is model-dependent.
- A property run uses `direction-covar=greater condition-hide=mean_log_expr` and the frozen MAGMA defaults, including its internal gene-level covariates and truncation. The three extension endpoints have zero discoveries across their separate property families.
- Circular shifts use 1,000 within-chromosome rotations and produce empirical p-values in increments of 1/1,001. The extension leaves diagnostic FDR blank. The anchor stores diagnostic BH values for its 441 rows. Both releases keep diagnostics outside their significance decisions.

## HD locus and influence review

The audit independently rebuilt the primary OLS family and both HD region exclusions for all 147 cell types from the retained specificity and saved MAGMA z-scores. The masks use inclusive overlap with **window-expanded MAGMA gene intervals** in GRCh37, with existing z-scores. They are separate gene-row exclusions. They provide no SNP-level conditioning or joint HTT-plus-MHC test.

| HD type I pneumocyte fit | Retained genes | Excluded | β | SE | p | FDR |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Primary | 14,891 | 0 | 2.0193 | 0.5762 | 0.0002296 | 0.03375 |
| HTT region, chr4:2–5 Mb | 14,865 | 26 | 1.9826 | 0.5743 | 0.0002791 | 0.04102 |
| MHC, chr6:25–34 Mb | 14,691 | 200 | 2.3784 | 0.6045 | 0.00004186 | 0.006153 |

HTT (Entrez 3064) is covered by the chr4 mask. Its MAGMA interval is 3,041,408–3,255,687, and its primary DFBETAS is 0.008493, below the flag threshold of 0.016390. The association persisted when removing those 26 gene rows. This supports a contribution from genes outside the masked interval, while regional LD, the GWAS repeat-sizing caveat, and correlated expression still limit a trans-modifier interpretation. The positive slope gives no direction of the time-to-milestone effect for an individual allele. [HD study, Extended Data Fig. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13132264/)

The primary R² is 0.000824, or 0.0824% of variation in gene z-scores. The covariate-adjusted FDR is 0.03060, the diagnostic circular-shift p is 3/1,001, and the Spearman FDR is 0.17107. No fine-group HD result passed FDR <0.05. Type I pneumocytes had extension-pooled FDR 0.10125 and MAGMA property FDR 0.58512. The omitted donor with the largest cell contribution (TSP14, 2,469 of 2,737 cells) left 268 cells across three contributing donors and FDR 0.00157. TSP25, TSP27 and TSP4 were the three omissions above the cutoff. Omitting a donor outside this group can still change the atlas-wide specificity and its BH family.

The audit recomputed DFBETAS for every gene in the seven reported primary fits and reconciled the saved positive flags, rank order, counts and Entrez IDs. The LBD and FTD leading three fits per endpoint are descriptive fallback associations. HD had 150 flags. The leading HD genes were NAPSA (DFBETAS 0.8024, gene p 1.12 × 10⁻⁷), SFTPD (0.1801, p 0.0142), and MS4A15 (0.1642, p 0.0470). Only NAPSA among these three meets the descriptive gene-level Bonferroni cutoff. DFBETAS measures change in a slope under individual gene deletion. It neither confirms a causal gene nor establishes locus independence or a brain cell mechanism.

## Provenance boundaries

The 50 entries in the frozen extension checksum ledger matched, including saved MAGMA aggregate gene and gene-correlation outputs, code and gate outputs. The live workspace recheck also matched five publisher payload hashes, three prepared SNP inputs, 69 pinned analysis assets and 12 anchor evidence files. The original release configuration stayed byte-identical. The anchor input digest matches `config/inputs.tsv`. The extension input digest matches `admission_manifest.json`, which binds the endpoint QC and input identities, reference panel and atlas assets. The verifier's saved stamp pins that admission manifest. The package copies the original tracked tree from the frozen commit and supplies a separate package checksum list for selected aggregate runtime evidence.

The extension row field `git_commit` identifies the initialization at `3c084d6`. The continuation included the input-list correction at `bacbe4a` and the robustness ordering and influence-collection repairs at `b247b4b`. The archive commit is `fc3de24`. See the frozen recovery record and checksum ledger for stage provenance. A full raw-input reproduction and an independent cohort replication remain outside this audit.

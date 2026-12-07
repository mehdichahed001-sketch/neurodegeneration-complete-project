# Central–peripheral release audit and evidence atlas

All 24 frozen families and 2,340 effects agree with raw MAGMA output and published family exports. 18 families had zero discoveries. Every family contains 48 HPA or 147 TS2 slots on 14,746 genes. Family-level BH was independently recomputed. Gate hashes and completion order were checked against the corresponding MAGMA console files. No association models or new hypothesis tests were run.

## AD discovery intersections

| Atlas | Both | Primary only | Rank only | Neither |
| --- | ---: | ---: | ---: | ---: |
| hpa_brain | 3 | 0 | 0 | 45 |
| ts2_body_ocular | 12 | 1 | 7 | 127 |

The HPA intersection contains lymphocytes, macrophages & monocytes, microglia. The TS2 intersection includes intermediate monocytes and macrophages and retains the ocular microglial annotation as ocular. This is within-atlas reproducibility of the discovery decision across two properties. Cross-atlas cell-label equivalence and shared causal genes were not tested.

## PD transformation discrepancies

- hpa_brain had 0 primary and 0 rank discoveries, with 6 coefficient sign changes among all 48 labels. The primary lead, orexinergic, had standardized β 0.01668, q 0.8411 and rank-property standardized β 0.02271, q 0.09236. The number of nominal p <0.05 slots changed from 1 to 9.
- ts2_body_ocular had 15 primary and 0 rank discoveries, with 35 coefficient sign changes among all 147 labels. The primary lead, retinal blood vessel endothelial cell, had standardized β 0.0288, q 0.01368 and rank-property standardized β 0.0137, q 0.3517. The number of nominal p <0.05 slots changed from 28 to 20.

Of the 15 PD TS2 primary discoveries, 15 retained a positive rank-property coefficient and 11 retained nominal p <0.05. Their rank q-values ranged from 0.259 to 0.791.

The PD properties change the predictor itself. The source genes, LD input, mean-expression adjustment, model direction, and number of BH slots remain fixed. The discrepancy is sensitivity to the expression definition. The observed coefficient changes and rank shifts do not supply an inferential test of differences.

## Control provenance

All archived score tables reproduced their Lai supplementary nominal and gene-BH fingerprints. The T2D package object equals the Zenodo T2D_2 score table after standardization, linking the control to Xue et al. The LDL quantile member identifies UK Biobank and carries gene-wise N=343,621. The schizophrenia member matches the Trubetskoy et al. entry, with archived gene-wise N up to 161,405 and the published study count of 320,404. These links identify studies or archive inputs. Exact upstream SNP-file accessions and the schizophrenia ancestry subset remain unresolved. The package and archive supply gene scores without matched MAGMA correlation files. Phenotype controls remain mean-adjusted OLS checks, with LD-aware compatibility established by the synthetic and original AD replay. [Lai et al. and supplements](https://doi.org/10.1038/s41467-025-63753-z) · [Archive](https://zenodo.org/records/15582078) · [Xue et al.](https://doi.org/10.1038/s41467-018-04951-w) · [Trubetskoy et al.](https://doi.org/10.1038/s41586-022-04434-5)

## Evidence atlas

The atlas has one row per endpoint × atlas × label. The 882 TS2 rows retain every original evidence-matrix value. The 288 HPA rows carry only applicable aggregate-expression results. Primary and rank properties retain their own effects, q-values, family IDs and gates. Missing legacy evidence on HPA is structural. There is no score, pooled q-value or imputation.

- [All 24 family checks](family_audit.tsv) · [AD label-level intersections](ad_intersections.tsv) · [PD label-level discrepancies](pd_properties.tsv)
- [Control sources](control_provenance.tsv) · [Control targets](control_targets.tsv) · [Frozen HPA marker pairs](../central-peripheral/hpa_marker_pairs.tsv) · [Integrated evidence atlas](evidence_atlas.tsv) · [Audit and immutable references](audit.qc.json)

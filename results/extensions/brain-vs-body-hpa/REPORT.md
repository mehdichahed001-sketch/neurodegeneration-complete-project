# Central–peripheral aggregated-expression gene-property analysis

Frozen design ebfebba. Completed 24 of 24 families and estimated 2,340 of 2,340 planned effects on 14,746 shared genes per tested slot.

## Inputs and checks

HPA v26.0 supplied all 48 brain aggregate profiles. TS2 supplied all 147 frozen body and ocular labels from 954,287 retained droplets and 23 donors. Of 14,785 genes shared across the six frozen primary score universes, 39 exact Ensembl keys were absent from HPA and 77 complete zero profiles were retained. HPA used log₂(1+nCPM). TS2 used the cell-weighted mean of the cube’s precomputed normalized log₂ expression within each label. Both predictors center the gene across labels, using either transformed expression or fractional midranks, and both condition on unweighted atlas mean expression.

The numerical suite and synthetic MAGMA check passed. The 14,857-gene AD intermediate-monocyte replay returned β=4.001, standardized β=0.049021, SE=0.72984 and p=2.1448e-08. Each matched the original saved row to its printed precision. All four HPA marker pairs passed. The control table below reports the frozen target labels.

| Control | Target | Genes | β | p | q | Target passed |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| hpa_archived_scz | ca1-3 excitatory | 14743 | 0.0655 | 3.41e-06 | 2.05e-05 | Yes |
| hpa_archived_scz | forebrain excitatory | 14743 | 0.106 | 2.64e-09 | 4.23e-08 | Yes |
| hpa_archived_scz | medium spiny neurons (msn) | 14743 | 0.0607 | 1.87e-05 | 9.95e-05 | Yes |
| hpa_archived_scz | mge derived interneuron | 14743 | 0.107 | 3.51e-08 | 2.81e-07 | Yes |
| T2D_bundled | type b pancreatic cell | 14183 | 0.354 | 6.79e-12 | 9.98e-10 | Yes |
| LDL_zenodo | hepatocyte | 14743 | 0.124 | 0.000157 | 0.00267 | Yes |

The archived schizophrenia gene-count fingerprint matches the Lai et al. supplement’s Trubetskoy et al. study entry. The exact SNP file, accession and ancestry subset remain unresolved. Schizophrenia, T2D and LDL provide gene-score-only inputs, so their frozen tests use mean-adjusted OLS. The synthetic and original AD replays check MAGMA compatibility separately. [Source evidence](../../../extensions/brain-vs-body-hpa/SOURCES.md)

## All 24 disease families

MAGMA v1.10 used the exact frozen endpoint gene-level LD inputs, default internal covariates and truncation, and a positive one-sided test conditional on mean expression. Each row below uses its own BH family. A completed family with zero discoveries had no label with positive β and q < 0.05. Top label refers to the smallest p-value within that family.

| Endpoint | Panel | Property | Status | Tested / planned | q < 0.05 | Top label | Standardized β | p | q |
| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| AD | HPA brain | primary | completed | 48 / 48 | 3 | macrophages & monocytes | 0.0442 | 5.59e-07 | 2.32e-05 |
| AD | HPA brain | rank_sensitivity | completed | 48 / 48 | 3 | microglia | 0.0375 | 6.97e-06 | 0.000335 |
| AD | TS2 body and ocular | primary | completed | 147 / 147 | 13 | granulocyte | 0.0382 | 7.56e-06 | 0.00111 |
| AD | TS2 body and ocular | rank_sensitivity | completed | 147 / 147 | 19 | colon macrophage | 0.0394 | 3e-06 | 0.000271 |
| PD | HPA brain | primary | completed | 48 / 48 | 0 | orexinergic | 0.0167 | 0.0194 | 0.841 |
| PD | HPA brain | rank_sensitivity | completed | 48 / 48 | 0 | orexinergic | 0.0227 | 0.00192 | 0.0924 |
| PD | TS2 body and ocular | primary | completed | 147 / 147 | 15 | retinal blood vessel endothelial cell | 0.0288 | 0.000192 | 0.0137 |
| PD | TS2 body and ocular | rank_sensitivity | completed | 147 / 147 | 0 | endothelial cell of arteriole | 0.0229 | 0.00194 | 0.259 |
| ALS | HPA brain | primary | completed | 48 / 48 | 0 | medium spiny neurons (msn) | 0.0223 | 0.00379 | 0.129 |
| ALS | HPA brain | rank_sensitivity | completed | 48 / 48 | 0 | hypothalamic vglut2+ neurons | 0.0229 | 0.0028 | 0.135 |
| ALS | TS2 body and ocular | primary | completed | 147 / 147 | 0 | type l enteroendocrine cell | 0.0224 | 0.0024 | 0.353 |
| ALS | TS2 body and ocular | rank_sensitivity | completed | 147 / 147 | 0 | type l enteroendocrine cell | 0.0237 | 0.00125 | 0.184 |
| LBD | HPA brain | primary | completed | 48 / 48 | 0 | neurosecretory | 0.0154 | 0.0208 | 0.512 |
| LBD | HPA brain | rank_sensitivity | completed | 48 / 48 | 0 | vglut3 neuron | 0.0121 | 0.0483 | 0.646 |
| LBD | TS2 body and ocular | primary | completed | 147 / 147 | 0 | langerhans cell | 0.0178 | 0.00978 | 0.948 |
| LBD | TS2 body and ocular | rank_sensitivity | completed | 147 / 147 | 2 | langerhans cell | 0.0267 | 0.000264 | 0.029 |
| FTD | HPA brain | primary | completed | 48 / 48 | 0 | schwann cells | 0.0141 | 0.0278 | 0.67 |
| FTD | HPA brain | rank_sensitivity | completed | 48 / 48 | 0 | schwann cells | 0.0167 | 0.0101 | 0.486 |
| FTD | TS2 body and ocular | primary | completed | 147 / 147 | 0 | keratocyte | 0.0132 | 0.0407 | 0.871 |
| FTD | TS2 body and ocular | rank_sensitivity | completed | 147 / 147 | 0 | salivary gland cell | 0.0187 | 0.00602 | 0.82 |
| HD modifier | HPA brain | primary | completed | 48 / 48 | 0 | upper rhombic lip-derived neurons | 0.0139 | 0.0406 | 0.855 |
| HD modifier | HPA brain | rank_sensitivity | completed | 48 / 48 | 0 | bergmann glia | 0.0135 | 0.0353 | 0.591 |
| HD modifier | TS2 body and ocular | primary | completed | 147 / 147 | 0 | conjunctival epithelial cell | 0.017 | 0.0131 | 0.602 |
| HD modifier | TS2 body and ocular | rank_sensitivity | completed | 147 / 147 | 0 | enterocyte of epithelium of large intestine | 0.02 | 0.00411 | 0.413 |

## Six-endpoint reading

- AD had 3 HPA and 12 TS2 labels below FDR in both properties. The frozen brain microglia and macrophage/monocyte profiles and the TS2 intermediate monocyte and macrophage profiles were among them. This is consistent with a shared myeloid expression component. A gene-level program comparison and locus sensitivity would be needed to assess whether the same genes drive the central and body associations.
- PD had 15 TS2 primary discoveries and 0 rank discoveries. The strongest primary label by p was retinal blood vessel endothelial cell. HPA dopaminergic estimates were negative with large positive-test q-values.
- LBD had 2 TS2 rank-only discoveries, Langerhans cell and the ocular microglial cell annotation. The frozen LBD brain targets and TS2 myeloid dendritic cell had no FDR discoveries in either property.
- ALS, sporadic FTD and the HD modifier endpoint had zero discoveries across both atlases and both properties.

## Motivated comparisons

The cross-atlas comparisons are descriptive. HPA aggregates across brain datasets and regions. The TS2 microglial cell label is ocular and TS2 contains no brain or spinal cord. HPA has no verified spinal motor-neuron label. HD concerns a CAG-adjusted clinical modifier among expansion carriers. Cell-type associations localize expression patterns correlated with gene-level signal and cannot establish a causal cell type.

| Endpoint | Panel | Label | Primary standardized β | Primary q | Rank standardized β | Rank q |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| AD | HPA brain | macrophages & monocytes | 0.0442 | 2.32e-05 | 0.0355 | 0.000453 |
| AD | HPA brain | microglia | 0.0429 | 2.32e-05 | 0.0375 | 0.000335 |
| AD | TS2 body and ocular | intermediate monocyte | 0.0264 | 0.0228 | 0.0352 | 0.00126 |
| AD | TS2 body and ocular | macrophage | 0.0245 | 0.0374 | 0.0337 | 0.00159 |
| PD | HPA brain | dopaminergic | -0.00262 | 0.994 | -0.00972 | 1 |
| LBD | HPA brain | dopaminergic | 0.0148 | 0.512 | 0.0119 | 0.646 |
| LBD | HPA brain | macrophages & monocytes | 0.0104 | 0.512 | 0.00967 | 0.646 |
| LBD | HPA brain | microglia | 0.00191 | 0.757 | 0.00629 | 0.646 |
| LBD | TS2 body and ocular | myeloid dendritic cell | 0.0103 | 0.948 | 0.0163 | 0.592 |
| FTD | HPA brain | forebrain excitatory | -0.00101 | 0.976 | -0.00331 | 0.98 |
| FTD | HPA brain | forebrain projection neurons | 0.00193 | 0.976 | 0.00169 | 0.94 |
| HD modifier | HPA brain | medium spiny neurons (msn) | 0.00674 | 0.855 | 0.00556 | 0.798 |
| HD modifier | TS2 body and ocular | type i pneumocyte | 0.0036 | 0.839 | 0.00567 | 0.874 |

## Deliverables

- [All effects with family membership, β, standardized β, SE, p, q and gate status](effects.tsv)
- [Family counts](families.tsv) and [motivated comparison effects](motivated_labels.tsv)
- [Full HPA controls](controls/hpa_brain.tsv), [full TS2 controls](controls/ts2_body_ocular.tsv) and [HPA marker pairs](hpa_marker_pairs.tsv)
- [Disease families](figures/disease.png), [rank sensitivity](figures/sensitivity.png) and [control figure](figures/controls.png)
- [Run provenance, numerical tests and checks](provenance.json) and [SHA256 ledger](checksums.sha256)
- [Reproduction and acceptance checks](../../../extensions/brain-vs-body-hpa/RUN.md)

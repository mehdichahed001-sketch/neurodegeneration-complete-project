# Ocular microglial annotation and exclusion sensitivity

The human approved use of the consortium Eye annotation on 6 December 2026,
before disease enrichment. Keep the atlas label `microglial cell` (CL:0000129)
and the existing primary grouping and eligibility rules. Report this group as
**consortium-labelled ocular microglia**, with mixed anatomical provenance.
The measurements apply to the Eye compartment. Interpret brain microglia only
using an independently sampled brain atlas. The original interpretation in
the frozen analysis plan predates the Eye inspection.

Use DecontX counts to audit detection and expression for published
human ocular microglial and myeloid markers, ocular macrophage and
monocyte markers, and retinal lineage markers. Compare to other annotated
Eye populations and tabulate the ocular microglial group by donor and source
site, including missing site. Report marker evidence descriptively.
The audit does not determine cell identity, anatomical origin, or eligibility.
[Human retinal markers](https://pmc.ncbi.nlm.nih.gov/articles/pmid/31653841/) ·
[Human ocular myeloid markers](https://www.jci.org/articles/view/205838) ·
[Human retinal lineage markers](https://pmc.ncbi.nlm.nih.gov/articles/PMC12261546/)

Predeclare `no_eye_microglia` for Track B in M8. Remove only retained
base groups where tissue is `Eye` and `cell_type` is `microglial cell`
from the cube. Keep the same normalization target, donor and cell thresholds,
and atlas gene filters. Recompute pooled complements and normalize
specificity over the remaining cell types. Record exclusions and gene
coverage. After G1, G2 and Track A–B agreement, use the frozen MAGMA z-scores
and the primary disease gene universe intersected with the sensitivity
variant's eligible genes. Apply the existing gene-loss limit and one-sided
OLS with BH within trait and variant. Report changes in slopes and FDR for
shared cell types, including myeloid populations, as a sensitivity. Keep the
full Eye tissue and its other cell types in both analyses.

The frozen primary GWAS eligibility, sample-size conventions, 20% SNP-loss
threshold, G1, and G2 apply in full.

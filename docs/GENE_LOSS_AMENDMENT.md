# Approved gene-loss protocol

Approved by the project owner on 6 December 2026 after reviewing the
atlas attrition and independent MAGMA QC, before G2 or disease
enrichment. The [original full-axis QC](../results/core/qc/original_specificity)
remains a failed historical check. Production now applies the
following stage-specific denominators independently to each variant.

| Stage | Denominator | Loss |
| --- | --- | --- |
| Cube | Distinct versioned genes in the verified atlas | Expected genes missing from the cube or with invalid statistics in retained groups |
| Specificity | Genes satisfying both frozen expression filters in retained groups | Genes lacking a finite specificity vector |
| Mapping | Expression-eligible autosomal protein-coding genes with finite specificity | Genes without a usable unique Entrez mapping |
| Per-trait score coverage | Uniquely mapped eligible Entrez IDs, before looking at scores | IDs absent from the trait's MAGMA output |
| Joint disease coverage | The same uniquely mapped IDs | IDs absent from at least one disease MAGMA output |

A loss greater than 10% at any of these transitions stops analysis.
An empty denominator, unresolved identifier ambiguity or inconsistent
counts requires investigation. Report score availability among genes
with preflight SNP support separately from the coverage limit.

Keep the ≥10 detected cells threshold, the ≥0.01 unweighted mean of
retained group means, and the frozen group definitions. Tabulate these
eligibility losses and biotype and chromosome exclusions separately.
G1 and both prespecified G2 checks must pass before disease enrichment.
The existing G2 control-specific overlap and complete-case checks apply.

[Original failed QC](../results/core/qc/original_specificity) ·
[Original G1 pass](../results/core/qc/g1_passed.json)

## Verification and G2

The verifier checked seven governed rows for each of 30 variants.
All 210 rows passed the 10% limit. The 238 primary exclusions reconcile
to 135 genes absent from the MAGMA gene-location file and 103 present
in the file without an eligible SNP for at least one trait. All genes
with preflight SNP support received scores. The production common
universe contains 14,857 unique Entrez IDs.

G2 passed for pancreatic beta cells with T2D (FDR 0.0001198, rank 1)
and for hepatocytes with LDL (FDR 0.00001305, rank 5), among 147 tested
cell types. The gate stamp records both G1 and G2.

[All denominators](../results/core/qc/gene_loss_denominators.tsv) ·
[Excluded gene ledger](../results/core/qc/primary_score_exclusions.tsv) ·
[G2 results](../results/core/qc/gates_report.md)

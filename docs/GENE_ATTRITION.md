# Proposed gene-loss denominators

This page preserves the proposal and the audit at the original full-axis
stop. The owner subsequently approved the stage-specific protocol.
[Approved amendment and verification](GENE_LOSS_AMENDMENT.md)

Apply the 10% technical-loss limit independently to each variant and
each transition below. A loss greater than 10% triggers a stop. An empty
eligible denominator, duplicate feature IDs, or irreconcilable gene axes
requires investigation before analysis.

| Transition | Proposed denominator | Count as loss |
| --- | --- | --- |
| Verified atlas to cube | All distinct versioned Ensembl features on the verified atlas axis | Expected features missing from the cube or unusable due to invalid sufficient statistics in the variant's retained groups |
| Specificity calculation | Features satisfying both frozen expression filters on retained groups for that variant | Expected features without a finite specificity vector |
| Entrez mapping | Protein-coding autosomal features with finite specificity that satisfy both frozen expression filters, counted **before** checking HGNC | Missing, invalid or ambiguous Entrez mappings |
| MAGMA score coverage | Uniquely mapped, expression-eligible protein-coding autosomal features with finite specificity, before inspecting any scores | IDs absent from each trait and, separately, IDs absent from the joint intersection |

Report the MAGMA coverage losses under their own heading. The last row
retains the existing M5 overlap safeguard. Such losses can reflect
reference or GWAS coverage as well as technical omissions. The proposal
does not reclassify missing scores as allowable exclusions.
To distinguish coverage from possible score loss, the score audit also
counts genes in the MAGMA gene-location file and genes with at least
one approved common SNP in their annotated window. It reports genes
with preflight SNP support but no score separately, using the number
with preflight support as that diagnostic's denominator.

Tabulate all GENCODE biotypes, chromosome eligibility, the ≥10-cell
detection filter and the ≥0.01 unweighted mean of group-level log
expression separately. These predetermined eligibility steps explain
attrition without spending the technical-loss allowance. Preserve
the original all-feature denominator and show its loss for each variant.

## Production cube audit

The audit covered 30 variants, including the 24 donor omissions and the
approved ocular-microglia exclusion. The original primary, paper-default
and fine audits reproduced their cell, group and gene counts exactly.
The audit also reconciled every stage against its biotype breakdown.
TSP13 had only Smart-seq2 cells, so its omission gives the same counts
as primary.

| Variant | Below detection | Detected but below mean | Expression eligible | Eligible for HGNC | Uniquely mapped |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary | 9,932 | 31,265 | 20,609 | 15,260 | 15,095 |
| Paper defaults | 8,975 | 31,399 | 21,432 | 15,595 | 15,426 |
| Fine | 9,985 | 32,480 | 19,341 | 14,567 | 14,414 |
| No testis | 9,967 | 31,231 | 20,608 | 15,260 | 15,095 |
| 3′ chemistry only | 10,146 | 30,994 | 20,666 | 15,257 | 15,086 |
| No ocular microglia | 9,934 | 31,268 | 20,604 | 15,261 | 15,096 |

All variants started with 61,806 features. Expression eligibility removed
65.32–68.71% of the full axis. For primary, 15,805 of 19,999 protein-coding
features, 4,007 of 18,027 lncRNAs and 148 of 10,142 processed pseudogenes
passed both expression filters. Among primary's retained features, the
biotype and chromosome restrictions excluded 4,804 non-protein-coding and
545 non-autosomal protein-coding features.

Every variant had zero missing cube features, invalid sufficient-statistic
features or nonfinite specificity vectors among genes passing the frozen
expression criteria. Mapping loss was 1.05–1.12% of eligible genes. All
mapping losses in this eligible set came from missing Ensembl IDs in the
dated HGNC file. The primary variant lost 165 of 15,260 at that step.

[All variant counts](../results/qc/gene_attrition.tsv) ·
[Biotype counts by variant](../results/qc/gene_attrition_by_biotype.tsv) ·
[Original failed QC](../results/qc/original_specificity)

## Independent MAGMA score coverage

MAGMA scored 18,201 AD genes, 18,246 PD genes and 18,047 European ALS
genes. The post-run SNP losses were 7.18%, 1.76% and 0.95% of
independently eligible common variants, respectively. All submitted
SNPs were accepted for each trait.
[Independent MAGMA QC](../results/qc/independent_magma.tsv)

Across all variants and traits, every mapped gene with preflight SNP
support had a MAGMA score, and every scored mapped gene had preflight
support. The common three-trait intersection lost 1.44–1.66% of
mapped genes across variants. For primary, 14,857 of 15,095 mapped
genes had all three scores. Of the 238 missing any score, 135 were
absent from the reference gene-location file and 103 had no approved
SNP in their window for at least one trait. These were provisional counts
at the original stop. The production verifier later reconciled the same
exclusions against the source gene and SNP-window tables.
[Per-variant score coverage](../results/qc/gene_attrition_score_overlap.tsv)

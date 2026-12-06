# Proposed gene-loss denominators

The original full-axis audit failed and remains the production stop.
This proposal is for review. G1, expression thresholds, variant definitions,
and the production checks retain their existing behavior.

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

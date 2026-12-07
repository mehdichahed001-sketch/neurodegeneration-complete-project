# Integrated submission index

The synthesis consolidates the completed neurodegeneration analyses and records where the evidence is robust across specifications, model-dependent, null within a defined family, or unavailable. Start with [the synthesis PDF](../../results/integrated-synthesis/synthesis.pdf) or its [Markdown source](../../results/integrated-synthesis/synthesis.md). Figures are supplied as vector PDF and SVG with PNG copies for preview.

## Evidence tables

| File | Unit and contents |
| --- | --- |
| [Endpoint data](../../results/integrated-synthesis/phenotype_sources.tsv) | One row per endpoint, with accessions and cohort denominators. NA indicates no such count in this compact inventory. |
| [Discovery overview](../../results/integrated-synthesis/endpoint_discoveries.tsv) | One row per endpoint with counts from the displayed families. Interpret each count within its own family. |
| [Family census](../../results/integrated-synthesis/family_census.tsv) | One row per archived disease family or stated secondary adjustment. Includes planned or archived slots, reported q counts, discovery counts and the diagnostic designation. Diagnostic rows without reported q have NA discovery counts. |
| [Evidence atlas](../../results/central-peripheral-audit/evidence_atlas.tsv) | One row per endpoint × atlas × cell label. Includes original seismic, leave-one-donor-out, LD-aware, conditional, LD-block deletion, donor-balanced and aggregate fields where applicable. The matrix has no composite score. |
| [Evidence atlas dictionary](../../results/central-peripheral-audit/AUDIT.md) | Interpretation of HPA and TS2 rows, structural missingness and model comparisons. |
| [Original associations](../../results/associations.tsv.gz) and [extension associations](../../results/gwas-extension/associations.tsv.gz) | Native long tables with estimates, errors, probability values, sensitivity labels and provenance. |
| [Aggregate effects](../../results/central-peripheral/effects.tsv) and [aggregate families](../../results/central-peripheral/families.tsv) | Complete HPA and TS2 aggregate effects and family summaries. Tables include effect direction, standardization, p/q and test status. |
| [LD driver blocks](../../results/scientific-enhancement-audit/ld_drivers.tsv) and [driver genes](../../results/scientific-enhancement-audit/ld_driver_genes.tsv) | Ranked and prespecified deletions, changes in original-model SE units and gene identities. All block results are archived in per-endpoint Parquet files in the reproducibility archive. |
| [Conditional contrasts](../../results/scientific-enhancement-audit/conditional_reciprocals.tsv) and [donor overlap](../../results/scientific-enhancement-audit/donor_overlap.tsv) | Reciprocal models, collinearity, and discovery overlap. Complete per-label donor effects are in the enhancement donor directory in the reproducibility archive. |
| [Original influential genes](../../results/influential/genes.tsv), [extension Bonferroni genes](../../results/gwas-extension/bonferroni_genes.tsv) and [ranked extension genes](../../results/gwas-extension/_influence.qmd) | Historical influence and association summaries. Full extension influential-gene tables appear under their frozen release paths in the reproducibility archive. |
| [Candidate selection](../../results/ad-myeloid-plasma/selection_decisions.tsv) and [molecular decisions](../../results/ad-molecular-gates/decisions.tsv) | All candidates and source slots with status and reason codes. Held and unavailable remain distinct from completed null tests. |
| [Numerical claim ledger](../../results/integrated-synthesis/numerical_claims.tsv) | Numerical values checked against native sources. The [verification summary](../../results/integrated-synthesis/verification.json) also records checks of family adjustments and release checksums. |

## Protocols, results and releases

| Freeze | Contents |
| --- | --- |
| `2e882f1` | Original TS2 workflows, controls and report in the [original release](../../report/report.pdf) and [audit trail](../../docs/). |
| `fc3de24`, `49150fc` | [Extension report](../../results/gwas-extension/extension_report.pdf), [admission manifest](../../exploratory/gwas-extension/admission_manifest.json), and [extension audit](../../exploratory/gwas-extension/freeze/AUDIT.md). |
| `3cc9a8e`, `35ec08f`, `2b76f25` | Frozen [enhancement design](../../exploratory/scientific-enhancement/) and [result audit](../../results/scientific-enhancement-audit/AUDIT.md). |
| `ebfebba`, `c8bc535` | [Aggregate protocol](../../exploratory/central-peripheral/PROTOCOL.md), [result report](../../results/central-peripheral/REPORT.md) and [control provenance](../../results/central-peripheral-audit/control_provenance.tsv). |
| `80beae0`, `b86410a`, `0177000` | [Candidate freeze](../../results/ad-myeloid-plasma/candidate_freeze.json), [molecular preflight](../../results/ad-molecular-preflight/) and [final molecular gate audit](../../results/ad-molecular-gates/GATE_REPORT.md). |

The reproducibility archive includes all listed materials, including the complete extension and enhancement tables under their existing release paths. The reviewer archive includes the manuscript, figures, core evidence tables and principal audit documents. Package paths remain relative to the release root. See [the replay guide](REPRODUCIBILITY.md).

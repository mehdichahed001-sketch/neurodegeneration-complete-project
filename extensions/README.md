# Supporting analyses

The [primary report](../report/report.pdf) includes the three post-hoc GWAS in its appendix. The supporting files below give the estimates, diagnostics and methods behind each follow-up.

| Question | Code | Supporting results |
| --- | --- | --- |
| Does the analysis extend to LBD, sporadic FTD or an HD progression modifier? | [Additional GWAS](additional-gwas/) | [Extension report](../results/extensions/additional-gwas/extension_report.pdf) |
| How sensitive are associations to donor weights and linked genes? | [Donor balance and LD blocks](donor-balance-and-ld-blocks/) | [Results](../results/extensions/donor-balance-and-ld-blocks/) |
| Do the same GWAS scores enrich brain and peripheral expression profiles? | [Brain versus body](brain-vs-body-hpa/) | [Atlas comparison](../results/extensions/brain-vs-body-hpa/REPORT.md) |
| Which results hold across endpoints and models? | [Six-trait summary](six-trait-summary/) | [Supporting synthesis](../results/extensions/six-trait-summary/synthesis.pdf) and [all ranked tests](../results/extensions/six-trait-summary/figures/six_endpoint_primary_ranks.png) |
| Was plasma-protein colocalization feasible? | [Eligibility assessment](plasma-coloc-feasibility/) | [No eligible pair proceeded to a fit](../results/extensions/plasma-coloc-eligibility/decisions.tsv) |

An [earlier six-phenotype audit](../provenance/archived-extension-audit/six_phenotypes.pdf) is preserved with the provenance records.

## Reproduce a supporting analysis

From the project root run `python3 workflow/scripts/prepare_replay.py`, then `cd .replay-work`. Use the pinned environments and stage the corresponding inputs. The integrated report uses saved intermediate files, including large local Parquet files and MAGMA output. Download or regenerate these before replaying the whole synthesis.

```bash
snakemake -s exploratory/gwas-extension/Snakefile --cores 2 --rerun-incomplete
snakemake -s exploratory/scientific-enhancement/Snakefile --cores 2 --rerun-incomplete
snakemake -s exploratory/central-peripheral/Snakefile --cores 2 --rerun-incomplete
snakemake -s exploratory/central-peripheral/audit/Snakefile --cores 1 --rerun-incomplete all
snakemake -s exploratory/ad-myeloid-plasma/preflight/Snakefile --cores 2 --resources ebi_requests=1 --rerun-incomplete all
snakemake -s exploratory/ad-myeloid-plasma/gates/Snakefile --cores 2 --resources ebi_requests=1 --rerun-incomplete all
```

```bash
python -m snakemake -s submission/integrated/Snakefile --cores 2 --forceall
```

For a byte-for-byte replay of a historical extension, use its original Git revision and inputs. For example, the donor-balance input checklist records the association file before its influence columns were restored. The [ref inventory](../provenance/FROZEN-REFS.tsv) identifies the revision for each historical analysis.

# Questions for human review

## Production atlas gene-loss stop

The precision repair passed production G1 in all 71 cell types.
The separate full-atlas specificity QC then stopped on the frozen 10%
gene-loss limit. All variants started with 61,806 features.

| Variant | Lost at detection | Lost at mean-expression filter | Retained | Total loss |
| --- | ---: | ---: | ---: | ---: |
| Primary | 9,932 | 31,265 | 20,609 | 66.66% |
| Paper defaults | 8,975 | 31,399 | 21,432 | 65.32% |
| Fine | 9,985 | 32,480 | 19,341 | 68.71% |

The two filters used the frozen thresholds and eligibility rules.
The loss calculation uses the complete feature-axis denominator,
including features ineligible under the expression filters.
The human approved the stage-specific protocol after reviewing the audit.
The original stop is kept as historical evidence. Verification under the
approved denominators and both G2 controls passed.
[Approved amendment and verification](GENE_LOSS_AMENDMENT.md)
[Production G1 result](../results/core/qc/g1_passed.json) ·
[Original failed QC](../results/core/qc/original_specificity) ·
[Approved denominator protocol](GENE_LOSS_AMENDMENT.md)

## Production G1 normal-tail rank ties resolved

The first production G1 run used a 20,000-cell draw across 28 tissues.
The package and streaming outputs have identical gene axes, cell-type
axes and nonfinite masks. Their maximum absolute difference is
`5.55e-16`. Spearman falls below the frozen >0.9999 cutoff in
erythrocytes (0.99857464), acinar cells (0.99953023), and neutrophils
(0.99982375). G1 therefore failed. Production stopped before full
specificity outputs, definitive MAGMA gene analysis and G2.

For these three types, the package returned positive subnormal scores
where streaming returned zero for 93, 28 and 62 genes, respectively.
This changes the ranks of the tied zeros. Direct evaluation in the
actual environments returned `2.885428351e-316` for R's
`pnorm(-38)` and zero for SciPy's `ndtr(-38)`. The frozen gate,
eligibility rules, and expression data are preserved.
[Original G1 QC evidence](../results/core/qc/g1_production_failure.json)

## Eye microglial annotation decision

The publisher-verified TS2 Eye H5AD contains 349 droplets from four
donors with `cell_ontology_class = microglial cell`,
`cell_ontology_id = CL:0000129`, and
`free_annotation = retina - microglia`. This conflicts with the
brief's statement that microglia are absent. The anatomical field
records 22 of these droplets as `NeuroretinaEtc`, 20 as
`Posterior`, 111 as `NA`, and 196 across other positions, including
71 as `LacrimalGland` and 56 as `Eyelid`. The annotations establish
an Eye ontology group. Its anatomical provenance needs review
before the full-atlas interpretation and group definitions can
be finalized.

The human approved the consortium label with an anatomical-provenance
caveat before atlas normalization. Production can resume using the
original grouping and eligibility rules. The audit and sensitivity
are documented in the [ocular protocol](OCULAR_MICROGLIA_PROTOCOL.md).
The anatomical distribution remains a limitation on interpretation.

## PD production prerequisites

The completed PD Catalog payload (GCST009325) passed MD5 and gzip checks.
Pre-shutdown Snakemake preflight found at most 13,469,708 possible EUR LD
matches out of 17,443,094 input SNPs, even allowing every reference
synonym candidate. The minimum loss was **22.78%**, above the brief's
20% stop threshold. The subsequent one-to-one diagnostic added 924
reciprocal coordinate and allele matches beyond exact rsIDs and
unique reference synonyms. It still left **22.77%** of the original
rows unmatched. The separate proposed MAF > 0.01 diagnostic left
**1.76%** unmatched among independently eligible common variants.
It retained 86 of the 90 published lead SNPs, with two present leads
below the frequency cut, including LRRK2 `rs34637584`. The human
approved the common-variant protocol for primary PD MAGMA and its
application to AD and ALS. The original all-variant audit remains
archived. Trait and reference QC govern the independent MAGMA run.
See the [coverage results](INSPECTION.md#common-variant-coverage-results-for-approval).

The recovery authorization allows independent acquisitions,
atlas validation and AD and European ALS preflight. The PD
coverage diagnostic leaves the PD LD preflight stamp absent.
At that recovery checkpoint, production G1 and G2 were pending. The retained inputs and
recovery checks are recorded in [ACCESS_LOG.md](ACCESS_LOG.md).

## Seismic archive access resolved

The seismic archive's public download returned HTTP 504. A file API
request timed out after 85 seconds without supplying bytes, and the
record's download-all route returned HTTP 403. The EUR LD archive has
since passed its publisher MD5 and ZIP CRC checks. Independent atlas
and GWAS work continued under the 6 December authorization.

The resumed range transfer completed and the full archive passed
its publisher MD5. The LDL and lymphocyte-count members passed
ZIP CRC in the verified archive. G2 follows the upstream milestones.

| Local path | Bytes | Publisher MD5 |
| --- | ---: | --- |
| `data/raw/zenodo/all_data.zip` | 6,256,534,587 | `cbb0b82b2ef0dfa4d7ebdfeed3930a28` |

From the repository root, the download helper uses the URLs and MD5
values in the manifest. It also verifies archives already placed at the
paths above and preserves resumable partial files.

```bash
bash workflow/scripts/download_all.sh seismic_all_data
```

See [ACCESS_LOG.md](ACCESS_LOG.md) for the retry outcomes.

## Independent validation still pending

- All 28 tissue MD5s, the full droplet count, the corrected stored-entry
  total and the positive-control labels are recorded in the
  [full acquisition audit](INSPECTION.md#complete-atlas-acquisition).
  The approved Eye annotation treatment is recorded above.
- The full AD release passed checksum, gzip, per-variant sample-size and
  common-variant coverage QC. European ALS and PD passed the approved
  common-variant input checks. PD's original all-variant audit remains
  archived. Refetched metadata
  checksums differ from the sidecar ledgers, while the biological
  payload expectations agree. See [INSPECTION.md](INSPECTION.md).
- The known R stack-imbalance warning recurred. Package and scran
  computations both completed in the successful G1 rerun.
- The fresh Heart, Bone Marrow and Pancreas transfers passed publisher
  MD5. Their earlier checksum-rejected copies remain retained.

## AD molecular preflight stop

The candidate freeze at 80beae0 is preserved. The new branch completed local AD, assay metadata, ancestry-panel and synthetic checks. Production fitting is held. Both exact eQTL Catalogue indexes were checksummed, but the regional HTTPS connection could not complete from this workspace. Run the regional-only retry with bash workflow/scripts/download_all.sh ad_molecular_regions. It checks the two exact TBI hashes and requests only the frozen eligible windows.

The MiGA per-region nominal files have no verified coordinate index. Request region-limited extracts before acquisition. UKB-PPP requires authorized Discovery EUR regional access and the deCODE portal requires a publisher token or authorized regional extract. Platform annotations are pinned even where raw objects remain unavailable. A regional copy must include signed nominal statistics, exact object checksums, independent lead definitions and sample or allele metadata. These blockers and applicable LD and cohort-overlap requirements are detailed in the [preflight report](../results/extensions/plasma-coloc-preflight/PREFLIGHT.md) and [intake configuration](../extensions/plasma-coloc-feasibility/preflight/intake.yaml).

## ADAM10 colocalization eligibility

The frozen Stage I sentinel rs602602 is A/T and excluded by the frozen allele rule. The final Catalogue supplement leaves one of the 84 Alasoo donors ancestry-unassigned, the nominal matched AD axis contains an N outlier, and the source's independent-lead architecture could not be certified. The authorized EBI retries are rate-limited and preserve validated cached ranges. Complete molecular regional coverage remains unavailable. No alternative plasma source was admitted or tested. See the [candidate-by-source decisions](../results/extensions/plasma-coloc-eligibility/decisions.tsv) and [gate audit](../results/extensions/plasma-coloc-eligibility/GATE_REPORT.md).

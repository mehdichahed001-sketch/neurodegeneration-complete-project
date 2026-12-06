# Questions for human review

## Eye microglial annotation and anatomical provenance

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

Confirm how the consortium's ontology label and anatomical field
should be used for this group. Record the decision before atlas
normalization and interpretation. Every Eye cell and original
annotation is preserved. The production runner stopped at M2
under the brief's data-content and ambiguous-label stop conditions.
Independent acquisitions finished and all 37 manifest inputs
passed checksum checks. G1 and G2 are pending.
[Metadata audit](INSPECTION.md#eye-microglial-annotation-review)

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
archived. Production G1 and trait QC still govern when MAGMA gene
analysis can run. See the [coverage results](INSPECTION.md#common-variant-coverage-results-for-approval).

The recovery authorization allows independent acquisitions,
atlas validation and AD and European ALS preflight. The PD
coverage diagnostic leaves the PD LD preflight stamp absent.
Production G1 and G2 remain pending. The retained inputs and
recovery checks are recorded in [ACCESS_LOG.md](ACCESS_LOG.md).

## Seismic archive access resolved

The seismic archive's public download returned HTTP 504. A file API
request timed out after 85 seconds without supplying bytes, and the
record's download-all route returned HTTP 403. The EUR LD archive has
since passed its publisher MD5 and ZIP CRC checks. Independent atlas
and GWAS work continued under the 6 December authorization.

The resumed range transfer completed and the full archive passed
its publisher MD5. The LDL and lymphocyte-count members passed
ZIP CRC in the verified archive. G2 awaits the upstream gate and
atlas review.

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
  Atlas production remains on hold for the Eye review above.
- The full AD release passed checksum, gzip, per-variant sample-size and
  common-variant coverage QC. European ALS and PD passed the approved
  common-variant input checks. PD's original all-variant audit remains
  archived. Refetched metadata
  checksums differ from the sidecar ledgers, while the biological
  payload expectations agree. See [INSPECTION.md](INSPECTION.md).
- Recheck the reproducible R stack-imbalance warning in the production
  G1 run. The package smoke test and the fixture comparison completed.
- The fresh Heart, Bone Marrow and Pancreas transfers passed publisher
  MD5. Their earlier checksum-rejected copies remain retained.

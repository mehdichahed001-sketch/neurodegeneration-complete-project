# Questions for human review

## Seismic archive access

The seismic archive's public download returned HTTP 504. A file API
request timed out after 85 seconds without supplying bytes, and the
record's download-all route returned HTTP 403. The EUR LD archive has
since passed its publisher MD5 and ZIP CRC checks. The seismic archive
is still required for the LDL control. Independent atlas and GWAS work
may continue under the 6 December authorization.

Can the seismic archive be acquired from another connection or provided
with the publisher checksum?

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

- Verify the remaining tissue files, the full droplet count, atlas-wide
  corrected nnz, feature coverage, and exact assay and positive-control
  labels against the H5ADs. The previous GENCODE and library-size decisions
  are recorded in [DECISIONS.md](DECISIONS.md).
- Complete the open AD, PD and harmonised ALS companion transfers and
  biological payload audits. The original European ALS payload passed
  checksum, gzip, sample-size and EUR LD preflight. AD and PD still need
  their per-variant sample-size checks before MAGMA. Refetched metadata
  checksums differ from the sidecar ledgers, while the biological
  payload expectations agree. See [INSPECTION.md](INSPECTION.md).
- Recheck the reproducible R stack-imbalance warning in the production
  G1 run. The package smoke test and the fixture comparison completed.
- Heart and Bone Marrow copies failed publisher MD5. The rejected bytes
  are retained beside the fresh transfers. Both tissues must pass
  verification before production atlas validation. The fresh Pancreas
  transfer passed and its control label was verified.

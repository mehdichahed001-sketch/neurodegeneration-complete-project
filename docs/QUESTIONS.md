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
- Complete biological GWAS checksum and gzip validation and per-variant
  sample-size QC. Refetched metadata checksums still differ from the
  sidecar ledgers. The biological payload expectations agree.
- Verify the finite, positive per-variant sample sizes and their ranges
  before running MAGMA. The ALS input uses the publisher's per-variant
  effective N with `ncol`. The manual and source-method distinction is
  recorded in [INSPECTION.md](INSPECTION.md).
- Recheck the reproducible R stack-imbalance warning in the production
  G1 run. The package smoke test and the fixture comparison completed.
- Heart, Bone Marrow and Pancreas copies failed publisher MD5. The
  rejected bytes are retained beside the fresh transfers. These tissues
  must pass verification before production atlas validation.

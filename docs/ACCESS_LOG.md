# Data access log

M2 discovery began after the analysis plan commit. The manifest records
the dated file inventory and published checksums.

| Source | Access observed | Initial state |
| --- | --- | --- |
| Figshare 27921984 v1 | Public file inventory and article metadata returned HTTP 200. | 28 H5AD entries registered. |
| GWAS Catalog GCST90027158, GCST009325, GCST90027164 | Legacy study REST routes returned HTTP 410. Official HTTPS file directories, checksums, and three harmonised metadata sidecars returned HTTP 200. | GRCh38 harmonised inputs identified. |
| Zenodo 15582078 | Public article API returned HTTP 200. | Published bundle verified at metadata level. LDL archive member pending. |
| MAGMA reference | CTG-linked Zenodo API and author repository's GitHub Contents API returned HTTP 200. | EUR archive and GRCh37 gene location selected. |
| HGNC | Public Google Cloud archive index returned HTTP 200. | Dated 2026-12-04 complete set selected. |

Optional Kunkle, Kim and lymphocyte input acquisition was outside this
M2 initiation checkpoint. Download outcomes are recorded separately below.

### M2 stop checkpoint

| Input | Local outcome |
| --- | --- |
| Ear H5AD | 199,624,331 bytes, MD5 matched. HDF5 metadata and 32 cells' count summaries inspected. |
| HGNC complete set 2026-12-04 | 17,067,523 bytes, MD5 matched. Header inspected. |
| MAGMA NCBI37.3 gene location | 678,086 bytes, verified against the official Git blob and locally recorded MD5. |
| 1,000 Genomes EUR | Acquisition paused at 274,386,944 of 505,745,085 bytes. Partial data retained at `ref/g1000_eur.zip.part`. No archive checksum or member inspection yet. |
| AD, PD and ALS | Headers readable from prefix requests. Full downloads, checksums, and file-level QC pending. |
| Remaining 27 atlas tissues and the seismic Zenodo bundle | Inventoried with publisher checksums. Local payload acquisition pending. |

Acquisition was paused for the atlas schema discrepancies below. See
[QUESTIONS.md](QUESTIONS.md). The download helper uses the publisher URLs and
MD5 values in [config/inputs.tsv](../config/inputs.tsv) and preserves resumable
partial files.

### Scientific review resumption

The default shell could not resolve external DNS. Approved network calls
reached Figshare, EBI, GENCODE and Zenodo metadata endpoints. Downloads
reuse the existing `.part` files. Available disk was 944 GiB, available
RAM was 22 GiB and six CPUs were visible.

| Input | Verified at this checkpoint |
| --- | --- |
| Atlas | Ear, Kidney and Testis payload MD5s match the Figshare manifest. 25 tissues remain to be verified. |
| References | GENCODE v41 GRCh38 comprehensive GTF, dated HGNC and NCBI37.3 gene locations match their recorded checksums. The EUR LD archive resumed from the retained partial. |
| GWAS | Refetched three harmonised YAMLs and directory checksum ledgers and the original ALS YAML. Biological payload checksums are unchanged. Full gzip, header and row-count checks remain pending. |
| Seismic Zenodo archive | File size and publisher MD5 are registered. Payload verification and LDL member identification remain pending. |

Refetching reproduced all three harmonised sidecar MD5 discrepancies.
The current sidecars agree with the directory ledgers on the biological
payload checksums.

| Accession | Refetched YAML MD5 | Published YAML MD5 |
| --- | --- | --- |
| GCST90027158 | `7aef61d69d331ee6f7787fc3174c886b` | `dfb2425b658694d029e838f4ce81d2e1` |
| GCST009325 | `75271d0c8a9a0b38bf4cdc60349ca750` | `209796367eeaea021fab344847c1103f` |
| GCST90027164 | `8229d02fca395da45a5cd237fbc8984f` | `68856380b32a800480a6250340b52c83` |

The seismic archive's registered API URL and publisher download URL
returned zero bytes in the available environment, including independent
range requests with 35–45 second limits. The publisher metadata reports
6,256,534,587 bytes and MD5 `cbb0b82b2ef0dfa4d7ebdfeed3930a28`.
No LDL archive member has been verified. Partial transfers were paused
at the M2 stop and retained for resumption.

| Transfer | Retained bytes |
| --- | ---: |
| Bladder | 1,351,823,360 |
| Pancreas | 211,320,832 |
| Stomach | 271,740,928 |
| Original European ALS | 20,852,736 |
| 1000 Genomes EUR LD archive | 395,186,176 |

[Publisher seismic archive](https://zenodo.org/records/15582078)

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

### 6 December resumption

The mandatory seismic archive was retried from WSL and Windows. TLS
completed on all six tested Zenodo IPv4 endpoints. Initial 1 KiB range
requests timed out before receiving a response. A longer range request
to the registered API endpoint returned an nginx HTTP 504 after 60.6
seconds. It returned a 160-byte error page. The full archive GET and the
resumed EUR LD reference GET also returned HTTP 504. The earlier
versions of the seismic archive have different published checksums.

Figshare and GWAS Catalog transfers advanced during the Zenodo diagnosis.
The checksum-verifying helper now supplies a project User-Agent and
retries connection refusals. The open input URLs and expected checksums
remain in [the manifest](../config/inputs.tsv). Zenodo documents
intermittent download failures and recommends identifiable User-Agents.
[Zenodo performance update](https://blog.zenodo.org/2026/09/15/2026-09-15-stability-and-performance-updates/)

A range request with the project-style User-Agent also returned HTTP 504
after 60.2 seconds. The mandatory archive still had no payload bytes.
Acquisition paused at the M2 stop. Rechecking local files verified 6 of 37
manifest entries with no checksum mismatches among complete files. The
partial payloads below were retained without passing them to inspection.

| Manifest key | Retained bytes |
| --- | ---: |
| `TS2_50850798` | 1,514,520,576 |
| `TS2_50850792` | 137,506,816 |
| `TS2_50850783` | 136,757,248 |
| `TS2_50850831` | 222,347,264 |
| `TS2_50851329` | 211,320,832 |
| `TS2_50851425` | 271,740,928 |
| `AD_bellenguez2022` | 10,772,480 |
| `ALS_vanrheenen2021_EUR` | 14,364,672 |
| `g1000_eur_archive` | 395,186,176 |
| `ALS_vanrheenen2021_EUR_original` | 26,947,584 |

### 6 December follow-up

The workspace shell could not resolve `zenodo.org`. Approved network
requests reached the publisher endpoints and returned the outcomes below.

| Input and route | Outcome |
| --- | --- |
| Seismic public file download, first 1 KiB | HTTP 504. No archive bytes saved. |
| Seismic file API, first 1 KiB | Timed out after 85 seconds with zero bytes. |
| Seismic record download-all API | HTTP 403. |
| EUR LD public file download, first 1 KiB | HTTP 504. The existing 395,186,176-byte partial was retained. |
| Historical CTG EUR LD URL, first 1 KiB | Redirected to the CNCR website and served HTML. |

The original manifest URLs and checksums remain in force.
[Seismic release](https://zenodo.org/records/15582078) ·
[EUR LD release](https://zenodo.org/records/24716621)

The resumed Figshare and GWAS Catalog transfers were paused at the M2
stop. Bladder advanced to 1,737,338,880 bytes and the AD harmonised
payload advanced to 17,952,768 bytes. The partial inspection reverified
6 of 37 manifest entries with zero mismatches. The other 31 entries
remain pending. The helper passed `bash -n`.

All four Python fixture tests passed with the pinned R environment
available, including the fixture comparison with seismicGWAS. The R
package example passed its three assertions and reproduced the
stack-imbalance warnings. Production M3 and G1 remain pending.

### EUR LD archive verified

The complete EUR LD archive is present at `ref/g1000_eur.zip`. Its
505,745,085 bytes match the publisher MD5
`b1d7683fad0b02a9b3e5c192b5e2a9c3`. Both `unzip -t` and Python's ZIP
CRC check verified all five members. The extracted SNP-major PLINK BED
header and length agree with 22,665,064 BIM records and 503 FAM records.
Member checksums are recorded in [INSPECTION.md](INSPECTION.md).

The seismic archive still returns HTTP 504. Its expected checksum and
download URL remain in the manifest. Figshare and GWAS Catalog transfers,
full-atlas validation, and independent MAGMA input preparation are
authorized to continue while seismic archive access is pending.

### Independent acquisition and validation checkpoint

Figshare and GWAS Catalog resumed with one writer per payload. At this
checkpoint three of 28 tissue H5ADs matched the Figshare MD5s and seven
tissues had 5,307,117,568 retained partial bytes. All four GWAS files
had resumed and held 160,681,984 partial bytes in total. No GWAS payload
had completed checksum and gzip validation. The AD payload endpoint
reported 1,140,755,970 bytes and advertised byte ranges. Some EBI
connections were refused and some Figshare requests stalled before
resumption.

The atlas scope reverified Ear, Kidney and Testis plus both gene
annotation inputs. The 21,592 droplet cells and 73,137,431 corrected
stored entries describe these three files. Production G1 remains
pending the other 25 complete H5ADs and the full count, annotation and
label checks. An isolated Snakemake dry run with all 28 tissue paths
scheduled both passes and the G1 comparison without a Zenodo input.
The real production dry run stopped on missing tissue paths.

Snakemake reverified the two LD reference inputs and extracted the
publisher's BIM, BED, FAM and synonym table. The T2D preparation rule
wrote 17,460 valid, unique Entrez rows. The seven Python tests and
three R package-example assertions passed. The R example still
emitted stack-imbalance warnings. A synthetic PD payload verified the
GWAS preparation rule and output schema. Full GWAS sample-size audits
and LD coverage checks remain pending. MAGMA was not run.

### Duplicate-writer audit and recovery

The live process audit found two curl processes with writable descriptors
for the Heart H5AD partial. One was an orphaned legacy process using
curl's internal retries. The other was the current lock-owning transfer.
The orphan alone was stopped. A subsequent descriptor audit found 12
writers for 12 distinct project partials and zero duplicate writers.
The other running transfers continued.

| Tissue | Publisher bytes | Rejected bytes | Observed MD5 |
| --- | ---: | ---: | --- |
| Heart | 1,375,752,255 | 1,389,662,271 | `b16b942986ff4d964aff9a297e040cee` |
| Bone Marrow | 1,222,840,322 | 1,222,840,322 | `205f2584fd2212b5ed612588858fe2fc` |
| Pancreas | 865,149,287 | 865,149,287 | `0b24558c3efda33ec2e8efbeb9a1e1b6` |

Each rejected copy was retained with a timestamped `.rejected` suffix,
and one fresh locked download was started for each tissue. The cause
of the Bone Marrow and Pancreas checksum failures was unverified.
Stomach completed and matched the publisher MD5. A partial atlas-scope
inspection reverified Stomach, Ear, Kidney, Testis and both annotation
files. Its four tissues contain 54,282 droplet cells and 154,629,883
stored corrected-layer entries. Full-atlas validation remains pending.

### Queue and resource checkpoint

The existing acquisition queue continued with 12 distinct active
targets and zero duplicate writers during the sampled intervals. TS2
advanced at 3.0–3.2 MiB/s and GWAS at 0.13–0.17 MiB/s. CPU utilization
was below 6%, available RAM was about 22 GiB, and swap usage was zero.
The Windows registry and volume query identified C: as the physical
backing volume for the WSL distro. It had about 234 GiB available at the
end of this check. The WSL workspace reported about 927 GiB free on its
virtual filesystem. Live samples are in `logs/acquisition_monitor.qc.jsonl`.

Skin completed with 615,423,037 bytes and the publisher MD5
`fa9d2c42b77df3fdf76f0d378db5c969`. The atlas-scope inspection
reverified it and the other four complete tissue files. The legacy
shell reported a parse error after Skin's verified promotion. The
current downloader passed Bash syntax validation, and the same queue
advanced to Uterus. All nine complete manifest inputs passed their
checksum recheck. The four GWAS payloads were still in progress.

### Acquisition forecast at 10:44 UTC

The byte counts use the Figshare, Zenodo and reference manifests and
HTTP 200 Content-Length responses from the four exact GWAS Catalog
payload URLs. The observed GWAS sizes are now in the manifest. Remaining
bytes subtract complete payloads and current resumable partials, with
checksum-rejected copies excluded. Rates use 12 consecutive 45-second
samples from the existing queue.

| Input | Remaining bytes | Observed rate | Estimated transfer time left |
| --- | ---: | ---: | ---: |
| TS2, all 28 tissues | 44,931,731,683 | 3.170 MiB/s aggregate | 3 h 45 min |
| AD, GCST90027158 | 963,558,914 | 39.0 KiB/s | 6 h 42 min |
| PD, GCST009325 | 336,564,395 | 38.3 KiB/s | 2 h 23 min |
| ALS, GCST90027164 original European | 40,426,778 | 38.4 KiB/s | 17 min |
| ALS, GCST90027164 harmonised companion | 175,353,585 | 38.6 KiB/s | 1 h 14 min |
| Seismic Zenodo archive | 6,256,534,587 | No progress | Unavailable while HTTP 504 persists |
| EUR LD ZIP, gene locations, GENCODE and HGNC | 0 | Complete | Verified |

The three disease GWAS files had 1,340,550,087 bytes left at
0.113 MiB/s combined. That represents about 3 h 8 min of transfer at
the measured aggregate rate. The AD estimate is longer because early
completions may leave the AD stream running at its observed per-file
rate. Forecasts exclude checksum and scientific validation time and
assume continued transfer at the sampled rates.

Pancreas was about 11 min from completion at its measured rate, Liver
about 17 min and Eye about 1 h 56 min. All three were already active,
along with the three disease GWAS inputs. The queue retained its 12
distinct writers. The Windows backing volume had about 228 GiB free,
with about 22 GiB of RAM available and no swap in use. The exact per-file
snapshot is in `logs/acquisition_eta.qc.json`. The validation watcher
remains active for newly completed GWAS and full-atlas inputs.

The eight atlas transfers included three temporary recovery slots.
The five main queue slots contributed 1.924 MiB/s. A queue forecast
using the per-slot rates and the existing size order projects about
7.1 hours from the snapshot if the recovery slots go idle. Lymph Node,
Fat and Lung are the three largest unstarted files at the snapshot.
They are queued to reuse the three recovery slots after Heart, Bone
Marrow and Pancreas verify. The forecast with that priority is about
5.6 hours. The main queue stays active, and the priority launcher
skips any file that has already started.

At 10:55 UTC the fresh Pancreas file matched its publisher MD5
`872196db64207435810028282d215dc8` at 865,149,287 bytes. The HDF5
inspection verified its annotation and resolved the configured T2D
control label from the file's Cell Ontology ID. See
[INSPECTION.md](INSPECTION.md).

The Liver transfer completed at 11:00 UTC and matched the publisher
MD5 `e2a2f54237b8a3df8b17d0d0c5dd1be1` at 986,694,079 bytes.
Its verified H5AD identifies the LDL target as `hepatocyte`.

The original European ALS transfer completed at 11:00 UTC. Its
197,291,290 bytes matched the publisher MD5
`705fa6657d75163d313138798ce9a579`. Snakemake completed full-payload
harmonization, EUR reference verification and LD overlap preflight.
The legacy validation watcher rejected the placement of the Snakemake
target after `--resources`. The corrected invocation used `--` before
the target, and a replacement watcher uses that ordering for the
remaining inputs. The acquisition workers continued throughout.

### Shutdown recovery and validation stop

The last Git checkpoint was `16305e7` and the worktree was clean.
The host process and file descriptor audit found no acquisition or
Snakemake workers, no project locks held, and no visible writable
descriptors for project partials. Lock files were retained. The prior
logs ended with DNS failures from Figshare and EBI. The Python and R
environment prefixes registered under `/tmp/ts2-env-*` were absent
after the shutdown.

The audit rehashed all 22 complete manifest inputs (15 of 28 TS2
tissues, three GWAS payloads, two reference files and two mapping
files). The three complete GWAS files also passed gzip integrity
checks. The four extracted EUR LD files matched the checksums from
the verified archive. Ten new verified digests were entered in the
manifest, including the fresh Heart and Bone Marrow copies.

Nine incomplete files (eight TS2 and AD) had the expected file
signatures and sizes matching the final downloader logs. They retain
16,430,589,844 bytes. The audit recorded their local first and last
64 KiB fingerprints. Publisher MD5 verification remains pending
until each transfer reaches its expected size.

| Full-sized TS2 partial | Bytes | Publisher MD5 | Observed MD5 |
| --- | ---: | --- | --- |
| Bladder | 3,932,499,489 | `334e891b8f26f614d5e17f86616b3a52` | `a44f37950df28093b88f0a024c900d53` |
| Blood | 3,037,527,756 | `ee5e2856c5e0173d280528cd0fa67cf7` | `00660463fca4dc776a1d3bdc4a999ac9` |
| Eye | 4,374,025,850 | `2564899788688da63d8a4e560cf64df1` | `5df0067118cc237b400a41877a9cd329` |

The three full-sized partials still match their pre-shutdown rejection
digests. Their bytes and the three earlier timestamped rejects were
preserved. Spleen, Vasculature and the seismic archive had no local
payload bytes. The atlas and GWAS queue has 26,204,438,474 bytes left,
excluding the seismic archive and counting each new checksum-rejected
transfer from zero. Per-file evidence is in
`logs/shutdown_recovery.qc.json` and
`logs/shutdown_recovery_partials.qc.json`.

PD tripped the 20% SNP-loss stop before shutdown. The queue and
watcher remain paused, with production G1, G2 and disease analyses
pending. After clearance, the locked downloader supports
`--restart-invalid` for `TS2_50850798`, `TS2_50850792` and
`TS2_50850831`. It retains rejected copies and starts those files
from byte zero. The ordinary queue resumes the nine shorter
partials at their retained offsets. Restore the pinned Python and R
environments before running the validation watcher.

### Resumed independent acquisition

The new authorization confines the PD coverage stop to that trait. The
host process and lock audit found the previous acquisition and validation
jobs inactive and Figshare, EBI and Zenodo DNS resolution restored. A
single persistent queue restarted with five atlas workers and one AD
worker. A separate locked worker retried the seismic archive. The
queue verified new downloads before promotion and quarantined complete
checksum rejects under their timestamped `.rejected` names before
starting those transfers from zero. The first live descriptor audit
found one writer per target across seven simultaneous downloads.
The Bladder, Blood and Eye rejects are all retained with timestamped
suffixes. Blood was quarantined by its locked worker. Bladder and
Eye were rehashed and quarantined under their individual file locks
while queued for fresh transfers.

Salivary Gland and Small Intestine completed and passed their
publisher checksums. The 17-tissue atlas metadata audit verified the
shared GENCODE axis and all three observed assay labels. Full-atlas
QC and G1 still require the remaining tissues. The pinned Python
environment was restored on persistent project storage and the
validation watcher was restarted with the PD preflight on hold and
the separate PD audit enabled.

The watcher reran European ALS harmonization, EUR LD reference
verification and the overlap preflight. It measured 9.68% minimum
loss against the original SNP count, below the 20% preflight
threshold. The AD preflight remains queued behind its checksum-verified
payload. The seismic archive is transferring and remains pending
verification and LDL extraction for G2.

At the 14:03 UTC checkpoint the AD transfer had 597,698,558 of
1,140,755,970 bytes and the Zenodo archive had 62,513,152 of
6,256,534,587. Both queue locks were held by their expected owners.
The R environment was recreated. GitHub's archive request for the
pinned package failed, so a persistent worker fetched the same pinned
commit over Git for local installation. The fallback was receiving
bytes at the checkpoint. The R package smoke test and full G1 were
still pending.

### Common-variant review checkpoint

The resumed acquisition and validation sessions stayed active.
Lung and Ovary completed and matched publisher MD5. The refreshed
atlas-scope metadata inspection verified 19 tissues and both
annotation files. These tissue files contain 505,763 droplet cells,
1,676,111,976 stored corrected entries and the same 61,806-feature
axis. Production atlas QC and G1 still require all 28 tissues.

The pinned seismicGWAS source installation finished before use.
The package-example smoke test passed all three assertions. The
known R stack-imbalance warning recurred. The Python suite passed
12 tests, including the restored R comparator fixture. The
standardized T2D control still has 17,460 unique, usable gene rows.
The seismic archive transfer is ongoing, so the LDL input for G2
remains pending.

The common-variant workflow completed on the full PD and original
European ALS payloads. The independent AD diagnostic worker is
waiting for the existing downloader's checksum-verified file.
Coverage results and the unchanged PD hold are recorded in
[INSPECTION.md](INSPECTION.md).

### Approved MAGMA preparation checkpoint

The human approved the common-variant amendment before gene analysis
and enrichment. The checksum-verified MAGMA v1.10 executable was
restored and the shared EUR reference annotation completed.
Primary PD and European ALS input QC passed. The common-variant AD
audit and subsequent input gate are queued behind the full download.
The idle validation watcher was switched to the full-atlas G1 target
while the common-variant workers handle the approved disease inputs.
Acquisition and Zenodo workers remained active through the change.

Tongue completed and passed publisher MD5. Atlas-scope inspection
reverified 20 tissues plus both annotation files. The verified
tissues contain 542,943 droplet cells, 1,832,419,957 stored corrected
entries and the same 61,806-feature axis. Full atlas G1 still needs
all 28 tissues. The Zenodo transfer remains active, with LDL
preparation and G2 pending.

### Frozen protocol execution checkpoint

The staged production runner verified that the analysis plan and
configuration match protocol commit `5a49484`. It waits for the
complete AD payload, runs AD input QC, waits for the full atlas,
then runs the atlas milestone, MAGMA, the common gene universe,
and G2 in dependency order. Status is updated in
`logs/frozen_protocol_status.tsv`, with workflow output in
`logs/frozen_protocol_run.out`.

Blood, Fat and Muscle completed and passed their publisher MD5
checks. The refreshed dataset inspection verified 23 tissues and
both annotation inputs. The tissue files inspected so far contain
760,799 droplet cells and 2,477,554,243 stored corrected entries,
already above the 32-bit sparse index limit. They have the same
61,806 features. These figures are acquisition QC. Production atlas
normalization awaits all 28 inputs.

AD, the remaining atlas files and the seismic archive continue
transferring. Bounded range workers use separate staging paths
and require the full publisher checksum before a staged file
can replace the need for a transfer. The existing primary partials
were retained. Figshare's parallel aria2 requests returned HTTP
403. A bounded curl request returned the exact HTTP 206 range
using the primary downloader's user agent, so the supplemental
atlas downloads use validated curl ranges.

The report methods draft is in `report/report.qmd`. Both control
members were inspected by byte range and CRC. Production LDL
and lymphocyte preparation retain the full Zenodo archive
MD5 prerequisite. G2's fixture tested ordinary positive controls,
an eligible beta-cell control failure, and the lymphocyte
fallback for an ineligible beta-cell group.

### AD input QC complete

The staged Bellenguez download passed gzip integrity and publisher
MD5, then was published at the recorded raw path at
15:28:43 UTC on 6 December. The original 773,030,012-byte partial
remains alongside the verified file. The full release passed the
6 December common-variant input QC. The workflow issued the AD
primary MAGMA input, and the production runner advanced to waiting
for the full atlas. [AD audit](INSPECTION.md#full-ad-payload-and-input-qc)

### Bladder and Lymph Node verified

The staged Bladder and Lymph Node copies passed publisher MD5.
The superseded sequential downloads were stopped after the verified
copies were present. Both original partials were kept, and the
main queue continued its other transfers. Partial atlas inspection
reverified 25 tissues and both annotation inputs. Eye, Spleen and
Vasculature are the remaining atlas transfers.

### Eye verified and atlas production held for review

The updated Eye H5AD passed publisher MD5 and metadata
inspection. The staged copy became the verified release input.
The superseded sequential transfer was stopped with its partial
preserved. The Eye annotation discrepancy stopped the production
runner while it was waiting for atlas inputs. Spleen, Vasculature
and Zenodo continue independently. [Scientific review](QUESTIONS.md#eye-microglial-annotation-decision)

### All 28 atlas tissue files verified

Spleen and Vasculature passed publisher MD5. Their superseded
transfers stopped with the original partials retained. The
acquisition-only watcher verified all 28 tissue files and both
annotation inputs, and measured the expected 1,093,048 droplet
cells. Production atlas processing remains on hold while the
Zenodo archive transfer continues. [Full atlas inventory](INSPECTION.md#complete-atlas-acquisition)

### Zenodo control archive verified

The range transfer finished and published `data/raw/zenodo/all_data.zip`
after the publisher MD5 matched. The original partial remains
separately retained. The complete ZIP contains both recorded control
members, and both passed CRC. A complete acquisition-only manifest
check recomputed the checksum of every payload and verified all
37 inputs. Production G2 awaits the upstream atlas review and gate.
[Archive inspection](INSPECTION.md#positive-control-archive-and-package-input-schema)

### Production restarted after the Eye decision

The approved Eye protocol released the atlas hold. Full verification
accepted the documented droplet and Smart-seq assay labels. The
workflow calculated corrected libraries for all 28 tissues and
constructed the sufficient-statistics cube after a string serialization
fix for categorical gene metadata.

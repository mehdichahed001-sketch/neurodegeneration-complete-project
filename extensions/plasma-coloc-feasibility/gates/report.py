"""Publish decision counts and independent metadata evidence for the frozen gate audit."""
from collections import Counter
import json
from pathlib import Path
import sys

from loci import digest, require, tsv


def main(out):
    qc=json.loads((out/"gate_audit.qc.json").read_text())
    decisions=Counter(r["decision"] for r in tsv(out/"decisions.tsv"))
    lead=qc["published_AD_sentinel"]
    variant,=qc["unconditioned_axis_n_outlier_variants"]
    ala=qc["retrieval"]["alasoo"]
    blue=qc["retrieval"]["blueprint"]
    require(qc["production_fits"]==0 and sum(decisions.values())==523,"Unexpected gate report scope")
    text=f"""# AD molecular eligibility follow-up

The branch preserves candidate freeze 80beae0 and preflight b86410a. No candidate, source, or model criterion was amended. Of 512 eligible-gene × source slots, {decisions['held']} had a regional payload but were held by scientific gates and {decisions['unavailable']} lacked a molecular payload or a qualified assay. The 11 complex-region exclusions remained outside retrieval. No colocalization was fitted.

## ADAM10 decision

- **AD lead failed.** Bellenguez Supplementary Table 5 identifies {lead['rsid']} at GRCh38 chr15:{lead['position']} as the ADAM10 locus sentinel. The frozen Stage I file confirms REF {lead['source_ref']}, ALT {lead['source_alt']}, and SNP N={lead['source_n']:,}. The prespecified A/T palindromic exclusion removes it. Supplementary Tables 3 and 4 contain no rows in the locked ADAM10 window. Their scope does not establish all signal architectures. No substitute sentinel or proxy was selected. [Bellenguez publication and supplement](https://doi.org/10.1038/s41588-022-01024-z)
- **Alasoo ancestry held.** The final Catalogue Supplementary Table 1 assigns 83 of 84 Alasoo donors to EUR and leaves one unassigned. Supplementary Table 2 and release-7 metadata both give 84 donors for unstimulated macrophages. The preprint classified 84 as EUR. The final source governs. An unassigned donor has no inferred ancestry. The final catalogue assigns all 197 BLUEPRINT study donors to EUR and reports 191 monocyte samples. [Final Catalogue publication and supplement](https://doi.org/10.1038/s41588-021-00924-w) · [Earlier preprint supplement](https://www.alphaxiv.org/abs/10.1101/2020.01.29.924266.pdf#page=26)
- **AD sample-size screen failed on the available nominal axis.** Of {qc['matched_snps']:,} matched, frequency-compatible, LD-orientable SNPs, {variant['rsid']} had AD N={variant['n_ad']:,} ({variant['cases']:,} cases and {variant['controls']:,} controls) compared with the median {qc['ad_n_median']:,}. That is outside the frozen 5% tolerance. Alasoo N was 84 for all matched SNPs. The conditioned axis could not be established, and the outlier was retained in the diagnostic without deletion.
- **Alasoo lead architecture remains unverified.** The pinned QTD000001 credible-set inventory was reachable but the transfer failed to complete. The partial file could not certify any signal count or absence. A nominal minimum p-value was not used as a lead. Pair-specific signed LD and overlap evidence also remain incomplete. [Catalogue r7 data access](https://www.ebi.ac.uk/eqtl/Data_access/)

## Cached regional retrieval

The retrieval workflow reuses SHA256-verified previous gene outputs and aligned 256 KiB byte blocks. Each block is tied to the source URI, index hash and pinned ETag. Concurrent processes share a filesystem lock and a minimum three-second interval between EBI requests, including retry attempts. The transport verifies HTTP 206 ranges and refuses bulk responses. Cached data remain available when a later range fails.

| Source | Complete loci | Cache hits in latest retry | Bytes served from cache | HTTP payload bytes in latest retry |
| --- | ---: | ---: | ---: | ---: |
| Alasoo | {ala['completed_loci']}/64 | {ala['cache_hits']} | {ala['bytes_served_from_cache']:,} | {ala['payload_bytes_from_http']:,} |
| BLUEPRINT | {blue['completed_loci']}/64 | {blue['cache_hits']} | {blue['bytes_served_from_cache']:,} | {blue['payload_bytes_from_http']:,} |

## Alternative plasma sources

- **INTERVAL Sun 2018** has 3,301 European-ancestry participants and one public directory per SOMAmer. The published release has a separate UniProt annotation map and chromosome-wide gzip files. Regional indexed access and candidate-specific independent lead availability remain unverified. [Publisher release instructions](https://www.phpc.cam.ac.uk/research/departmental-research-units/ceu/molecular-epidemiology/proteins) · [Study](https://doi.org/10.1038/s41586-018-0175-2)
- **Fenland Pietzner 2021** analyzed 10,708 European-descent participants. Synapse identifies the SomaLogic summary-statistics folder and its versioned assay mapping file. Download permission, an unambiguous UniProt crosswalk and indexed cis-region availability remain open. [Synapse inventory](https://www.synapse.org/Synapse:syn51761394) · [Study](https://doi.org/10.1126/science.abj1541)
- **SCALLOP INF1 Zhao 2023** analyzed 91 Olink inflammation proteins in 15,150 European-ancestry participants. The authors provide per-protein METAL files and a GWAS Catalog accession range. INTERVAL contributed to the study, so the two resources cannot be presumed independent. Regional indexed access and candidate-specific assay availability remain unverified. [Publisher release instructions](https://www.phpc.cam.ac.uk/research/departmental-research-units/ceu/molecular-epidemiology/proteins) · [Study](https://doi.org/10.1038/s41590-023-01588-w)

No alternative outcome, sentinel or candidate-specific pQTL result was read. An alternative source remains outside the locked comparison grid pending a separate pre-outcome amendment.

[Decision for every candidate and source](decisions.tsv) · [AD lead inventory](published_ad_leads.tsv) · [Ancestry evidence](ancestry.tsv) · [ADAM10 and cache QC](gate_audit.qc.json) · [Alternative plasma metadata](alternative_plasma_metadata.tsv)
"""
    (out/"GATE_REPORT.md").write_text(text)
    (out/"checksums.sha256").write_text("".join(
        f"{digest(path)}  {path}\n" for path in sorted(out.iterdir()) if path.is_file() and path.name!="checksums.sha256"))


if __name__=="__main__":
    main(Path(sys.argv[1]))

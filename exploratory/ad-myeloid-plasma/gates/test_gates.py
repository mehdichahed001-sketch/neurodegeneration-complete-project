"""Cache integrity, release identity, range restrictions and frozen gate tests."""
import json
from pathlib import Path

import pytest

from cache import BLOCK_BYTES, CombinedCache, parse_headers, retry_seconds
from gate_audit import ancestry, published_ad_leads
from loci import tsv


def test_aligned_cache_reuses_blocks_across_adjacent_regions(tmp_path):
    c=CombinedCache("https://fixture","tbi","etag",tmp_path)
    data=bytes(range(256))*((2*BLOCK_BYTES)//256)+b"\x01\x02\x03"
    requests=[]

    def read(start,end):
        requests.append((start,end))
        c.size=len(data)
        return data[start:end+1]

    c._download=read
    assert c.ranged(BLOCK_BYTES-5,BLOCK_BYTES+2)==data[BLOCK_BYTES-5:BLOCK_BYTES+3]
    assert len(requests)==2
    warm=CombinedCache("https://fixture","tbi","etag",tmp_path)
    warm._download=lambda *_: pytest.fail("Warm overlapping range performed network I/O")
    assert warm.ranged(BLOCK_BYTES-1,BLOCK_BYTES+23)==data[BLOCK_BYTES-1:BLOCK_BYTES+24]
    assert warm.hits==2
    (warm.store/"0.bin").write_bytes(b"corrupt")
    with pytest.raises(ValueError,match="Invalid cached range"):
        warm.ranged(1,4)


def test_http_requires_expected_etag_and_content_range():
    ok='HTTP/1.1 206 Partial Content\nContent-Range: bytes 4-9/100\nETag: "locked"\n'
    assert parse_headers(ok,4,9,'"locked"',100)==(100,6)
    with pytest.raises(ValueError,match="ETag"):
        parse_headers(ok,4,9,'"other"',None)
    with pytest.raises(ValueError,match="regional range"):
        parse_headers('HTTP/1.1 200 OK\nContent-Length: 100\n',4,9,'"locked"',100)
    assert parse_headers('HTTP/1.1 429 Slow down\nRetry-After: 180\n',4,9,'"locked"',100)==(429,"180")
    assert retry_seconds("180")==180


def test_released_ad_sentinel_excluded_and_ancestry_conflict_resolved_from_final_source():
    loci=tsv("results/ad-molecular-preflight/loci.tsv")
    lead=[r for r in published_ad_leads(loci) if r["symbol"]=="ADAM10"]
    assert len(lead)==1 and lead[0]["rsid"]=="rs602602" and lead[0]["is_palindromic"]
    rows={r["source"]:r for r in ancestry()}
    assert (rows["alasoo"]["EUR"],rows["alasoo"]["unassigned"])==(83,1)
    assert (rows["blueprint"]["EUR"],rows["blueprint"]["dataset_donors"])==(197,191)


def test_complete_gate_decisions_never_call_held_or_unavailable_loci():
    out=Path("results/ad-molecular-gates")
    rows=tsv(out/"decisions.tsv")
    qc=json.loads((out/"gate_audit.qc.json").read_text())
    assert len(rows)==523 and len({(r["entrez"],r["source"]) for r in rows})==523
    assert sum(r["decision"]=="not_queried_frozen_hold" for r in rows)==11
    assert set(r["production_models"] for r in rows)=={"0"} and qc["production_fits"]==0
    fail=qc["unconditioned_axis_n_outlier_variants"]
    assert len(fail)==1 and fail[0]["rsid"]=="rs75277548" and fail[0]["n_ad"]==91222

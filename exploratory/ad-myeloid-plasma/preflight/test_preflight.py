"""Check scoped retrieval and strict synthetic preflight without live access."""
import gzip
from pathlib import Path
import struct
import zlib

import pytest

from catalogue import RemoteBgzf, bins, chunks, read_index
from loci import freeze_candidates, tsv
from reference import RegionalReference, windows
from synthetic import run


def bgzf(data):
    comp = zlib.compressobj(wbits=-15)
    content = comp.compress(data)+comp.flush()
    length = len(content)+26
    return (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
            +struct.pack("<H",length-1)+content+struct.pack("<II",zlib.crc32(data),len(data)))


def test_tbi_query_recovers_exact_virtual_offsets(tmp_path):
    one=b"first\nleft\nmiddle\n"
    two=b"right\nlast\n"
    chunk1,chunk2=bgzf(one),bgzf(two)
    start,end=len(b"first\n"),(len(chunk1)<<16)+len(b"right\n")
    bin_id=bins(123,133)[-1]
    raw=(b"TBI\x01"+struct.pack("<8i",1,0,1,2,2,35,0,2)+b"1\0"
         +struct.pack("<iIiQQiQ",1,bin_id,1,start,end,1,start))
    path=tmp_path/"fixture.tbi"
    path.write_bytes(gzip.compress(raw))
    cols, axis=read_index(path)
    assert cols==(0,1) and chunks(axis["1"],123,133)==[(start,end)]
    transport=RemoteBgzf("unused")
    transport.ranged=lambda left,right:(chunk1+chunk2)[left:right+1]
    assert b"".join(transport.blocks(start,end))==b"left\nmiddle\nright\n"


def test_reference_window_coordinates(tmp_path):
    path=tmp_path/"slice.fa.gz"
    with gzip.open(path,"wt") as stream:
        stream.write(">chr1:10:13\nACG\n>chr1:20:22\nTA\n")
    lookup=RegionalReference(path)
    assert [lookup.get("chr1",i) for i in [10,11,13,14,21,22,23]]==[None,"A","G",None,"T","A",None]
    table=[{"chrom":"chr1","status":"pinned","grch38_start":s,"grch38_end":e} for s,e in [(1,2),(2,4),(7,8)]]
    assert windows(table)=={"chr1":[(0,4),(6,8)]}


def test_actual_frozen_scope():
    loci=tsv(Path("results/ad-molecular-preflight/loci.tsv"))
    assert len(loci)==64 and {r["entrez"] for r in loci}=={r["entrez"] for r in freeze_candidates()}


def test_required_synthetic_controls():
    assert run()["passed"]

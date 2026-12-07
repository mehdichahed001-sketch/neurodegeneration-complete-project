"""Retrieve only UCSC hg38 bases needed to reference-check locked cis windows."""
from bisect import bisect_right
import gzip
import hashlib
import json
from pathlib import Path
import re
import struct
import sys
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor

from loci import tsv, require

URI = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit"
ETAG = '"31cb17b0-514f9499d2180"'
SIZE = 835393456
BASES = tuple(bytes((b"TCAG"[(i >> shift) & 3] for shift in (6, 4, 2, 0))) for i in range(256))


def checked_range(start, stop):
    request = Request(f"{URI}?range={start}-{stop-1}",
                      headers={"Range": f"bytes={start}-{stop-1}", "User-Agent": "AD-scope-audit/1"})
    with urlopen(request, timeout=18) as handle:
        require(handle.status == 206 and handle.headers.get("ETag") == ETAG
                and handle.headers.get("Content-Range") == f"bytes {start}-{stop-1}/{SIZE}",
                "UCSC did not return the exact pinned byte range")
        data = handle.read(stop-start+1)
    require(len(data) == stop-start, "Incomplete UCSC byte range")
    return data


def windows(loci):
    out = {}
    for row in loci:
        if row["status"] == "pinned":
            out.setdefault(row["chrom"], []).append((int(row["grch38_start"])-1, int(row["grch38_end"])))
    for chrom, regions in out.items():
        union = []
        for start, end in sorted(regions):
            if union and start <= union[-1][1]:
                union[-1] = (union[-1][0], max(union[-1][1], end))
            else:
                union.append((start, end))
        out[chrom] = union
    return out


def index(header):
    endian = ">" if header[:4] == bytes.fromhex("1a412743") else "<"
    signature, version, count, reserved = struct.unpack_from(endian+"IIII", header)
    require(signature == 0x1A412743 and version == reserved == 0, "Unrecognized UCSC 2bit header")
    pos, offsets = 16, {}
    for _ in range(count):
        size = header[pos]
        pos += 1
        chrom = header[pos:pos+size].decode()
        pos += size
        offsets[chrom] = struct.unpack_from(endian+"I", header, pos)[0]
        pos += 4
    return endian, offsets


def fetch_chromosome(task):
    chrom, regions, offset, endian = task
    unsigned = endian+"I"
    a = checked_range(offset, offset+8)
    length, n_blocks = struct.unpack(endian+"II", a)
    n_meta_end = offset+8+n_blocks*8
    n_index = checked_range(offset+8, n_meta_end+4)
    coords = struct.unpack(endian+str(n_blocks*2+1)+"I", n_index)
    mask_n = coords[-1]
    packed = n_meta_end+8+mask_n*8
    out = []
    for start, stop in regions:
        stop = min(length, stop)
        first, last = start//4, (stop+3)//4
        blob = checked_range(packed+first, packed+last)
        seq = bytearray(b"".join(BASES[value] for value in blob)[start-first*4:stop-first*4])
        for n_start, n_size in zip(coords[:n_blocks], coords[n_blocks:2*n_blocks], strict=True):
            lo, hi = max(n_start, start), min(n_start+n_size, stop)
            if lo < hi:
                seq[lo-start:hi-start] = b"N"*(hi-lo)
        out.append((chrom, start, stop, bytes(seq)))
    return out


class RegionalReference:
    def __init__(self, path):
        self.regions = {}
        with gzip.open(path, "rb") as handle:
            for header, sequence in zip(handle, handle, strict=True):
                chrom, start, end = header[1:].decode().strip().split(":")
                seq = sequence.rstrip(b"\r\n")
                require(len(seq) == int(end)-int(start), "Regional FASTA slice length differs")
                self.regions.setdefault(chrom, []).append((int(start), int(end), seq))
        self.starts = {chrom: [r[0] for r in rows] for chrom, rows in self.regions.items()}

    def get(self, chrom, pos1):
        rows = self.regions.get(chrom)
        if rows is None:
            return None
        index = bisect_right(self.starts[chrom], pos1-1)-1
        if index < 0:
            return None
        start, end, seq = rows[index]
        return chr(seq[pos1-1-start]) if pos1 <= end else None


def main(locus_file, fasta, qc):
    fasta.parent.mkdir(parents=True, exist_ok=True)
    qc.parent.mkdir(parents=True, exist_ok=True)
    union = windows(tsv(locus_file))
    endian, offsets = index(checked_range(0, 65536))
    jobs = [(chrom, regions, offsets[chrom], endian) for chrom, regions in sorted(union.items())]
    with ThreadPoolExecutor(max_workers=4) as pool:
        pieces = [row for rows in pool.map(fetch_chromosome, jobs) for row in rows]
    with fasta.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as handle:
        for chrom, start, stop, seq in pieces:
            handle.write(f">{chrom}:{start}:{stop}\n".encode()+seq+b"\n")
    d = {"source_uri": URI, "source_etag": ETAG, "publisher_object_md5": "dcc3ea27079aa6dc3f9deccd7275e0f8",
         "full_object_downloaded": False, "windows": len(pieces),
         "bases": sum(len(part[3]) for part in pieces)}
    with fasta.open("rb") as handle:
        d["regional_fasta_sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
    qc.write_text(json.dumps(d, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))

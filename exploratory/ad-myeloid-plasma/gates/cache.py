"""Resumable indexed EBI retrieval with a shared filesystem rate limit."""
from contextlib import contextmanager
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

import yaml

from catalogue import RemoteBgzf, fetch, PLAN
from loci import digest, freeze_candidates, require, tsv

PRIOR = Path("data/ad-molecular-preflight")
RELEASE_QC = Path("results/ad-molecular-preflight/preflight.qc.json")
BLOCK_BYTES = 256 * 1024
PINS = {"blueprint": '"b24f3b3a-5f8ab0190fe13"', "alasoo": '"81ef974c-5f8aafb16c306"'}


@contextmanager
def locked(path):
    with path.open("a+") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def stable_json(path, payload):
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(payload, sort_keys=True) + "\n")
    os.replace(tmp, path)


def parse_headers(text, start, stop, expected_etag, known_size):
    responses = list(re.finditer(r"^HTTP/\S+\s+(\d{3})[^\n]*\n", text, re.M))
    require(bool(responses), "No HTTP response header")
    final = responses[-1]
    headers = {key.lower(): value.strip() for line in text[final.end():].splitlines()
               if ":" in line for key, value in [line.split(":", 1)]}
    status = int(final[1])
    if status in (429, 503):
        return status, headers.get("retry-after")
    r = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", headers.get("content-range", ""))
    require(status == 206 and r is not None, f"EBI did not return a regional range (HTTP {status})")
    first, last, total = map(int, r.groups())
    require(first == start and last == min(stop, total - 1) and total > first
            and headers.get("etag") == expected_etag and known_size in (None, total),
            "Batched response ETag, total length or requested byte coordinates differ")
    return total, last-start+1


def retry_seconds(value):
    if value is None:
        return 4
    if value.isdigit():
        return int(value)
    try:
        deadline = parsedate_to_datetime(value)
        return max(0, (deadline-datetime.now(timezone.utc)).total_seconds())
    except (ValueError, TypeError, OverflowError):
        return 4


class CombinedCache(RemoteBgzf):
    """Cache complete aligned byte blocks, never a genome-wide data download."""

    def __init__(self, uri, index_hash, etag, root):
        super().__init__(uri)
        self.etag = etag
        identity = f"{uri}\n{index_hash}\n{etag}\n{BLOCK_BYTES}"
        self.root = root
        self.store = root / hashlib.sha256(identity.encode()).hexdigest()
        self.store.mkdir(parents=True, exist_ok=True)
        self.hits = 0
        self.cached_bytes = 0

    def _download(self, start, stop):
        with TemporaryDirectory(dir=self.store, prefix="request-") as tmp:
            meta, body = Path(tmp)/"header", Path(tmp)/"payload"
            for attempt in range(2):
                clock_path = self.root/"next-request"
                with locked(self.root/"ebi.lock"):
                    now = time.time()
                    next_time = float(clock_path.read_text()) if clock_path.exists() else now
                    if next_time-now > 120:
                        raise OSError("EBI Retry-After is pending; completed ranges remain cached")
                    time.sleep(max(0, next_time-now))
                    clock_path.write_text(str(time.time()+3))
                    self.requests += 1
                    result = subprocess.run(["curl", "--silent", "--show-error", "--proto", "=https",
                                             "--max-time", "35", "--connect-timeout", "8",
                                             "--max-filesize", str(BLOCK_BYTES),
                                             "--range", f"{start}-{stop}", "--dump-header", str(meta),
                                             "--output", str(body), self.uri], capture_output=True, text=True)
                    raw = meta.read_text() if meta.exists() else ""
                    if result.returncode == 0:
                        total, length = parse_headers(raw, start, stop, self.etag, self.size)
                        if total in (429, 503):
                            seconds = max(3, retry_seconds(length))
                            clock_path.write_text(str(time.time()+seconds))
                            if seconds > 120 or attempt == 1:
                                raise OSError(f"EBI HTTP {total}; retry deferred by {seconds:g} seconds")
                            continue
                        value = body.read_bytes()
                        require(len(value) == length, "EBI HTTP range is incomplete")
                        self.size = total
                        self.bytes += len(value)
                        return value
                    error = result.stderr.strip()
                    if "HTTP" in raw:
                        total, length = parse_headers(raw, start, stop, self.etag, self.size)
                        if total in (429, 503):
                            clock_path.write_text(str(time.time()+max(3,retry_seconds(length))))
                    meta.unlink(missing_ok=True)
                    body.unlink(missing_ok=True)
            raise OSError(error or "EBI regional transport failed repeatedly")

    def _block(self, offset):
        key = self.store/f"{offset}.bin"
        note = key.with_suffix(".json")
        with locked(self.store/f"{offset}.lock"):
            if key.exists() and note.exists():
                stamp = json.loads(note.read_text())
                data = key.read_bytes()
                total = stamp["total"]
                require(self.size in (None,total) and len(data)==min(BLOCK_BYTES,total-offset)
                        and stamp["offset"] == offset and stamp["etag"] == self.etag
                        and hashlib.sha256(data).hexdigest() == stamp["sha256"], "Invalid cached range")
                self.size = total
                self.hits += 1
                self.cached_bytes += len(data)
                return data
            data = self._download(offset,offset+BLOCK_BYTES-1)
            tmp = key.with_suffix(f".{os.getpid()}.tmp")
            tmp.write_bytes(data)
            os.replace(tmp,key)
            stable_json(note, {"offset":offset,"total":self.size,"etag":self.etag,
                               "sha256":hashlib.sha256(data).hexdigest()})
            return data

    def ranged(self, start, end):
        require(0 <= start <= end and end-start < 1024*1024, "Invalid indexed byte range")
        offset = start//BLOCK_BYTES*BLOCK_BYTES
        data = []
        while offset <= end and (self.size is None or offset < self.size):
            data.append(self._block(offset))
            offset += BLOCK_BYTES
        return b"".join(data)[start%BLOCK_BYTES:start%BLOCK_BYTES+end-start+1]


def main(source,output,qc,staging):
    rows = tsv("results/ad-molecular-preflight/loci.tsv")
    require({r["entrez"] for r in rows} == {r["entrez"] for r in freeze_candidates()} and len(rows)==64
            and all(r["status"]=="pinned" for r in rows), "Frozen retrieval scope changed")
    config = yaml.safe_load(PLAN.read_text())["sources"][source]
    remote = CombinedCache(config["nominal_url"],config["index_sha256"],PINS[source],staging/"blocks")
    output.mkdir(parents=True, exist_ok=True)
    qc.parent.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(RELEASE_QC.read_text())["retrieved_region_checksums_and_qc"].get(source,{})
    for key, stamp in manifest.items():
        path = PRIOR/source/f"{key}.tsv.gz"
        require(key in {r["entrez"] for r in rows} and digest(path)==stamp["sha256"]
                and stamp["etag"]==PINS[source], "Invalid prior regional payload")
        target=output/path.name
        if not target.exists():
            target.write_bytes(path.read_bytes())
            stable_json(output/f"{key}.tsv.json",stamp)
    report={}
    try:
        report.update(fetch(source,rows,PRIOR/"GRCh38.required.fa.gz",PRIOR/"meta",output,remote=remote))
    except (OSError,ValueError,TimeoutError) as error:
        report["blocked"]=str(error)
    report.update({"source":source,"sha256s_verified_for_prior_loci":len(manifest),"host_spacing_seconds":3,
                   "planned_loci":len(rows),"completed_loci":len(list(output.glob("*.tsv.json"))),
                   "cache_hits":remote.hits,"bytes_served_from_cache":remote.cached_bytes,
                   "payload_bytes_from_http":remote.bytes,"http_attempts":remote.requests,"release_etag":remote.etag})
    stable_json(qc,report)


if __name__=="__main__":
    main(sys.argv[1],*map(Path,sys.argv[2:]))

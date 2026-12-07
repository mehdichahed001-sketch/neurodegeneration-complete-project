"""Retrieve eQTL Catalogue r7 BGZF chunks using pinned TBI indexes and HTTP ranges."""
from collections import Counter
import gzip
import json
from pathlib import Path
import struct
import sys
from time import monotonic, sleep
from urllib.error import URLError
from urllib.request import Request, urlopen
import zlib

import yaml

from harmonize import finite, normalize, register
from loci import digest, require, tsv
from reference import RegionalReference

PLAN = Path("exploratory/ad-myeloid-plasma/preflight/intake.yaml")
FIELDS = ("chromosome","position","variant","molecular_trait_id","gene_id","beta","se",
          "ref","alt","an","ac","maf","pvalue","r2")


def bins(start, end):
    end -= 1
    return [0, *[offset+i for offset, shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]
                  for i in range(start>>shift,(end>>shift)+1)]]


def read_index(path):
    data = gzip.decompress(path.read_bytes())
    require(data[:4] == b"TBI\x01", "Unexpected index magic")
    nref, fmt, seq, beg, end, meta, skip, nlen = struct.unpack_from("<8i", data, 4)
    names = data[36:36+nlen].rstrip(b"\0").decode().split("\0")
    require(nref == len(names) and fmt == 0 and seq > 0 and beg > 0, "Unexpected TBI format")
    p, output = 36+nlen, {}
    for chrom in names:
        nbin = struct.unpack_from("<i", data, p)[0]
        p += 4
        mapping = {}
        for _ in range(nbin):
            b, count = struct.unpack_from("<Ii", data, p)
            p += 8
            mapping[b] = list(struct.iter_unpack("<QQ", data[p:p+16*count]))
            p += 16*count
        count = struct.unpack_from("<i", data, p)[0]
        p += 4
        linear = [t[0] for t in struct.iter_unpack("<Q", data[p:p+8*count])]
        p += 8*count
        output[chrom] = (mapping,linear)
    return (seq-1,beg-1),output


def chunks(index,start,end):
    tree, linear = index
    low = linear[start>>14] if start>>14 < len(linear) else 0
    union = []
    ordered = sorted((max(lo,low),hi) for b in bins(start,end) for lo,hi in tree.get(b,[]) if hi > low)
    for lo,hi in ordered:
        if union and (lo>>16) <= (union[-1][1]>>16):
            union[-1] = (union[-1][0],max(hi,union[-1][1]))
        else:
            union.append((lo,hi))
    return union


class RemoteBgzf:
    def __init__(self,uri):
        self.uri, self.etag, self.size = uri,None,None
        self.last, self.bytes, self.requests = 0,0,0

    def ranged(self,start,end):
        # Pace requests to the public catalogue host and refuse unexpected bulk transfer.
        latest = None
        for _ in range(2):
            sleep(max(0,2.2-(monotonic()-self.last)))
            self.last = monotonic()
            self.requests += 1
            request = Request(self.uri,headers={"Range":f"bytes={start}-{end}","User-Agent":"AD-cis-coverage/1"})
            try:
                with urlopen(request,timeout=12) as response:
                    data_range = response.headers.get("Content-Range","")
                    require(response.status == 206 and data_range.startswith(f"bytes {start}-"),
                            f"EBI refused indexed partial transfer: HTTP {response.status} {data_range}")
                    bound, size = (int(x) for x in data_range.rsplit("-",1)[-1].split("/"))
                    etag = response.headers.get("ETag")
                    require(etag and (self.etag is None or etag == self.etag)
                            and (self.size is None or self.size == size) and bound == min(end,size-1),
                            "EBI reference object identity or HTTP bounds changed")
                    self.etag,self.size = etag,size
                    data = response.read(bound-start+2)
                    require(len(data)==bound-start+1,"Truncated BGZF byte range")
                self.bytes += len(data)
                return data
            except (URLError,TimeoutError) as err:
                latest = err
        raise OSError(f"EBI regional byte ranges unavailable: {latest}")

    def blocks(self, first, last):
        position = first>>16
        while position <= last>>16:
            data = self.ranged(position,min((last>>16)+65535, position+1024*1024-1))
            i = 0
            while position+i <= last>>16 and i+18 <= len(data):
                block_start = position+i
                require(data[i:i+4] == b"\x1f\x8b\x08\x04" and data[i+12:i+14] == b"BC",
                        "Non-BGZF data at indexed offset")
                length = struct.unpack_from("<H",data,i+16)[0]+1
                if i+length > len(data):
                    break
                block = zlib.decompress(data[i:i+length],wbits=31)
                left = first & 0xffff if block_start == first>>16 else 0
                right = last & 0xffff if block_start == last>>16 else len(block)
                yield block[left:right]
                i += length
            require(i > 0,"Incomplete BGZF member")
            position += i


def fetch(source,loci,fasta,staging,output,remote=None):
    cfg = yaml.safe_load(PLAN.read_text())["sources"][source]
    uri = cfg["nominal_url"]
    idx = staging / (uri.rsplit("/",1)[-1]+".tbi")
    require(digest(idx) == cfg["index_sha256"],"Tabix checksum differs")
    column_positions, data_index = read_index(idx)
    f = remote if remote is not None else RemoteBgzf(uri)
    require(f.uri == uri, 'Unexpected transport source')
    header = zlib.decompressobj(31).decompress(f.ranged(0,65535)).splitlines()[0].decode().split("\t")
    require(set(FIELDS).issubset(header) and [header[i] for i in column_positions] == ["chromosome","position"],
            "eQTL header does not match published columns")
    names = {key:header.index(key) for key in FIELDS}
    reference = RegionalReference(fasta)
    for row in loci:
        gene, chrom = row["stable_ensembl"],row["chrom"]
        out = output / f'{row["entrez"]}.tsv.gz'
        qc = out.with_suffix(".json")
        if qc.exists() and out.exists() and json.loads(qc.read_text()).get("sha256") == digest(out):
            continue
        c = chrom if chrom in data_index else chrom.removeprefix("chr")
        start, end = int(row["grch38_start"]), int(row["grch38_end"])
        observed, rejected, counts = {},set(),Counter()
        for lo,hi in chunks(data_index[c],start-1,end):
            payload = b"".join(f.blocks(lo,hi))
            for raw in payload.splitlines():
                vals = raw.decode().split("\t")
                require(len(vals) == len(header), "Truncated tabix row")
                if vals[names["gene_id"]].split(".")[0]!=gene:
                    continue
                x = {key:vals[i] for key,i in names.items()}
                pos=int(x["position"])
                if not start <= pos <= end:
                    continue
                counts["raw_target_rows"] += 1
                require(x["molecular_trait_id"].split(".")[0] == gene and x["chromosome"].removeprefix("chr")==c.removeprefix("chr"),
                        "EBI molecular trait or chromosome changed")
                an,ac = finite(x["an"]),finite(x["ac"])
                af = ac/an if an and ac is not None else None
                value, reason = normalize(x["alt"],x["ref"],finite(x["beta"]),finite(x["se"]),af,
                                          reference.get(chrom,pos),info=finite(x["r2"]))
                if value is None or not an or af is None or af < 0 or af > 1 or an%2 or an/2>cfg["n"]:
                    counts[reason if value is None else "invalid_n_or_allele_count"] += 1
                    continue
                ref,alt,beta,se,frequency=value
                if reason!="direct" or x["variant"]!=f"{chrom}_{pos}_{ref}_{alt}":
                    counts["declared_variant_disagrees_with_reference"] += 1
                    continue
                counts["accepted_before_dedup"] += 1
                register(observed,rejected,(chrom,pos,ref,alt),(beta,se,frequency,int(an/2),x["pvalue"]),counts)
        counts["retained"] = len(observed)
        loss = sum(counts[k] for k in ("invalid_effect","ref_mismatch","invalid_n_or_allele_count",
                                      "declared_variant_disagrees_with_reference","conflict_rows"))
        eligible = loss+counts["retained"]+counts["concordant_alias"]
        with out.open("wb") as stream, gzip.GzipFile(fileobj=stream,filename="",mode="wb",mtime=0) as archive:
            archive.write(b"chrom\tpos\tref\talt\tbeta_alt\tse\taf_alt\tn\tp\n")
            for key,val in sorted(observed.items()):
                archive.write(("\t".join(map(str,(*key,*val)))+"\n").encode())
        qc.write_text(json.dumps({"counts":dict(counts),"url":uri,"etag":f.etag,"sha256":digest(out),
                                  "technical_loss_fraction":loss/eligible if eligible else None,
                                  "gate_passed":bool(eligible and loss/eligible<=.2)},
                                 sort_keys=True)+"\n")
    return {"uri":uri,"etag":f.etag,"payload_bytes":f.bytes,"range_requests":f.requests}


def main(source,locus_path,fasta,staging,output,summary):
    rows=tsv(locus_path)
    require(len(rows)==64 and all(r["status"]=="pinned" for r in rows),"Unexpected query scope")
    output.mkdir(parents=True,exist_ok=True)
    summary.parent.mkdir(parents=True,exist_ok=True)
    result={}
    try:
        result.update(fetch(source,rows,fasta,staging,output))
    except (OSError, ValueError, TimeoutError) as error:
        result["blocked"] = str(error)
    result["completed_loci"]=len(list(output.glob("*.tsv.json")))
    result["planned_loci"]=len(rows)
    summary.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main(sys.argv[1],*map(Path,sys.argv[2:]))

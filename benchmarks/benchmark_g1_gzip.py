"""Measure gzip compression on the same decoded prefixes of production G1 matrices."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("matrices", nargs="+", type=Path)
args = parser.parse_args()

prefix_size = 32 * 1024 * 1024
block_size = 1024 * 1024
levels = (9, 6, 3, 1)
writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow(("matrix", "decoded_sha256", "decoded_bytes", "level", "repeat",
                 "write_seconds", "read_seconds", "compressed_bytes"))

with TemporaryDirectory() as directory:
    output = Path(directory) / "matrix.mtx.gz"
    for matrix in args.matrices:
        with gzip.open(matrix, "rb") as stream:
            data = stream.read(prefix_size)
        if len(data) != prefix_size:
            raise ValueError(f"{matrix} contains fewer than {prefix_size} decoded bytes")
        digest = hashlib.sha256(data).hexdigest()
        blocks = memoryview(data)
        for repeat in range(3):
            order = levels if repeat % 2 == 0 else levels[::-1]
            for level in order:
                start = perf_counter()
                with gzip.open(output, "wb", compresslevel=level) as stream:
                    for offset in range(0, len(blocks), block_size):
                        stream.write(blocks[offset:offset + block_size])
                write_seconds = perf_counter() - start
                start = perf_counter()
                with gzip.open(output, "rb") as stream:
                    decoded = stream.read()
                read_seconds = perf_counter() - start
                if decoded != data:
                    raise ValueError("Decoded Matrix Market payload differs")
                writer.writerow((matrix.name, digest, len(data), level, repeat + 1,
                                 f"{write_seconds:.6f}", f"{read_seconds:.6f}", output.stat().st_size))
                sys.stdout.flush()

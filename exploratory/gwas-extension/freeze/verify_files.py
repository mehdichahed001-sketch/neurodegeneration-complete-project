"""Check the bytes of each file listed in the portable package manifest."""
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[3]
ledger = root / "PACKAGE_SHA256.txt"
count = 0
for line in ledger.read_text().splitlines():
    expected, name = line.split("  ", 1)
    with (root / name).open("rb") as handle:
        actual = hashlib.file_digest(handle, "sha256").hexdigest()
    if actual != expected:
        raise SystemExit(f"Checksum mismatch: {name}")
    count += 1
print(f"Verified {count} package files.")

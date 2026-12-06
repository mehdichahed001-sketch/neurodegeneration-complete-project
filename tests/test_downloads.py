import csv
import hashlib
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def downloader(tmp_path):
    for directory in ("config", "workflow/scripts", "data/raw/atlas", "bin"):
        (tmp_path / directory).mkdir(parents=True)
    shutil.copy(ROOT / "workflow/scripts/download_all.sh", tmp_path / "workflow/scripts")
    with (tmp_path / "config/inputs.tsv").open("w") as handle:
        fields = ["key", "kind", "source_url", "filename", "bytes", "md5_expected", "access"]
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerow(dict(key="fixture", kind="atlas", source_url="https://example.invalid/file",
                             filename="fixture.h5ad", bytes=9, md5_expected=hashlib.md5(b"abcdefghi").hexdigest(),
                             access="open"))
    curl = tmp_path / "bin/curl"
    part = tmp_path / "data/raw/atlas/fixture.h5ad.part"
    env = dict(os.environ, PATH=f"{curl.parent}:{os.environ['PATH']}")
    command = ["bash", "workflow/scripts/download_all.sh"]
    return tmp_path, curl, part, env, command


def test_restart_retains_bad_copy_and_promotes_only_verified_bytes(downloader):
    root, curl, part, env, cmd = downloader
    part.write_bytes(b"wrongbytes")
    curl.write_text("""#!/usr/bin/env python3
import sys
from pathlib import Path
out = Path(sys.argv[sys.argv.index("--output") + 1])
assert not out.exists()
out.write_bytes(b"abcdefghi")
""")
    curl.chmod(0o755)
    subprocess.run([*cmd, "--restart-invalid", "fixture", "fixture"], cwd=root, env=env, check=True)
    rejected, = part.parent.glob("*.rejected.*")
    assert rejected.read_bytes() == b"wrongbytes"
    assert part.with_suffix("").read_bytes() == b"abcdefghi"
    qc = json.loads((root / "logs/download_all.qc.json").read_text())
    assert qc["files_requested"] == qc["files_verified"] == 1
    assert qc["files"][0]["rejected_partial"]["md5"] == hashlib.md5(b"wrongbytes").hexdigest()


def test_retry_advances_existing_partial_offset(downloader):
    root, curl, part, env, cmd = downloader
    part.write_bytes(b"abc")
    curl.write_text("""#!/usr/bin/env python3
import sys
from pathlib import Path
out = Path(sys.argv[sys.argv.index("--output") + 1])
start = out.stat().st_size
assert start in (3, 6) and "--retry" not in sys.argv
with out.open("ab") as handle:
    handle.write(b"def" if start == 3 else b"ghi")
sys.exit(28 if start == 3 else 0)
""")
    curl.chmod(0o755)
    subprocess.run([*cmd, "--restart-invalid", "fixture"], cwd=root, env=env, check=True)
    assert part.with_suffix("").read_bytes() == b"abcdefghi"
    assert not list(part.parent.glob("*.rejected.*"))
    qc = json.loads((root / "logs/download_all.qc.json").read_text())
    assert qc["files"][0]["attempts"] == [{"start_bytes": 3, "end_bytes": 6, "curl_exit": 28},
                                          {"start_bytes": 6, "end_bytes": 9, "curl_exit": 0}]


def test_curl_retains_lock_if_its_parent_exits(downloader):
    root, curl, part, env, cmd = downloader
    part.write_bytes(b"abc")
    curl.write_text("""#!/usr/bin/env python3
import os
import signal
from pathlib import Path
Path("started").write_text(f"{os.getpid()} {os.getppid()}")
signal.pause()
""")
    curl.chmod(0o755)
    worker = subprocess.Popen([*cmd, "fixture"], cwd=root, env=env, start_new_session=True)
    try:
        marker = root / "started"
        deadline = time.monotonic() + 10
        while (not marker.exists() or len(marker.read_text().split()) != 2) and time.monotonic() < deadline:
            time.sleep(.02)
        original, parent = map(int, marker.read_text().split())
        os.kill(parent, signal.SIGTERM)
        worker.wait(timeout=10)
        contender = subprocess.run([*cmd, "fixture"], cwd=root, env=dict(env, TS2_DOWNLOAD_QC="logs/contender.qc.json"),
                                   capture_output=True, text=True, timeout=10)
        assert contender.returncode == 1
        assert "no retry started" in contender.stdout
        assert int(marker.read_text().split()[0]) == original
        assert part.read_bytes() == b"abc"
    finally:
        # This session contains only the synthetic wrapper, helper and fake curl.
        try:
            os.killpg(worker.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        worker.wait(timeout=10)

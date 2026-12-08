import os
from pathlib import Path
import runpy

import pytest


@pytest.mark.skipif(os.name == "nt", reason="The raw replay uses Linux or WSL2 links")
def test_replacing_association_outputs_updates_all_readers(tmp_path):
    script = Path(__file__).resolve().parents[1] / "workflow/scripts/prepare_replay.py"
    main = runpy.run_path(str(script))["main"]
    published = tmp_path / "results/core"
    published.mkdir(parents=True)
    main(tmp_path)
    work = tmp_path / ".replay-work/results"
    for name in ("associations.tsv", "associations.tsv.gz"):
        (published / name).write_bytes(b"previous")
        output = work / "core" / name
        output.unlink()
        output.write_bytes(b"replacement")
        assert (published / name).read_bytes() == b"replacement"
        assert (work / name).samefile(published / name)
    main(tmp_path)

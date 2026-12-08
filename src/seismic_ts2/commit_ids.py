"""Resolve commit IDs recorded before the author-metadata rewrite."""

from pathlib import Path


def remap_commit(commit_id: str) -> str:
    rows = (Path(__file__).resolve().parents[2] / "provenance/COMMIT_REMAP.tsv").read_text().splitlines()[1:]
    pairs = [row.split("\t") for row in rows]
    matches = [new for old, new in pairs if old.startswith(commit_id)]
    if not matches and sum(new.startswith(commit_id) for _, new in pairs) == 1:
        return commit_id
    if len(matches) != 1:
        raise ValueError(f"Expected one mapped commit for {commit_id}, found {len(matches)}")
    return matches[0][: len(commit_id)]

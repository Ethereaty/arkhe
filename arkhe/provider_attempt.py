"""Per-invocation directories for external, non-resumable COI providers."""
from __future__ import annotations
from pathlib import Path
from tempfile import mkdtemp
import re


def new_attempt(output_dir: str | Path) -> Path:
    base = Path(output_dir).expanduser()
    if base.is_symlink():
        raise ValueError("Provider output directory cannot be a symbolic link")
    base.mkdir(parents=True, exist_ok=True)
    return Path(mkdtemp(prefix="attempt-", dir=base.resolve()))


def reported_seed(text: str) -> int | None:
    seeds = set(re.findall(r"^\s*Seed:\s*(\d+)\b", text, re.MULTILINE | re.IGNORECASE))
    return int(seeds.pop()) if len(seeds) == 1 else None

#!/usr/bin/env python3
"""Generate deterministic SHA-256 inventories for ARKHE releases."""

from __future__ import annotations

import argparse
import hashlib
import tempfile
from pathlib import Path


EXCLUDED_SOURCE_DIRECTORIES = {
    ".git",
    ".mypy_cache",
    ".pytest_cache",
    ".ruff_cache",
    ".venv",
    "venv",
    "env",
    "pipcache",
    ".pip-cache",
    "__pycache__",
    "build",
    "dist",
    "htmlcov",
}
EXCLUDED_SOURCE_FILES = {".DS_Store"}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_files(root: Path) -> tuple[Path, ...]:
    selected: list[Path] = []
    for path in root.rglob("*"):
        if not path.is_file() or path.is_symlink():
            continue
        if path.name in EXCLUDED_SOURCE_FILES or path.name == ".env" or path.name.startswith(".env."):
            continue
        relative = path.relative_to(root)
        if relative.as_posix() == "SHA256SUMS":
            continue
        if any(part in EXCLUDED_SOURCE_DIRECTORIES for part in relative.parts):
            continue
        if any(part.endswith(".egg-info") for part in relative.parts):
            continue
        selected.append(path)
    return tuple(sorted(selected, key=lambda item: item.relative_to(root).as_posix()))


def distribution_files(root: Path) -> tuple[Path, ...]:
    dist = root / "dist"
    return tuple(
        sorted(
            (
                path
                for path in dist.iterdir()
                if path.is_file()
                and path.name != "SHA256SUMS"
                and path.suffix in {".whl", ".gz"}
            ),
            key=lambda item: item.name,
        )
    )


def write_inventory(base: Path, output: Path, files: tuple[Path, ...]) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"{sha256_file(path)}  ./{path.relative_to(base).as_posix()}"
        for path in files
    ]
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=output.parent,
        prefix=f".{output.name}.",
        delete=False,
    ) as handle:
        temporary = Path(handle.name)
        handle.write("\n".join(lines) + ("\n" if lines else ""))
    temporary.replace(output)
    output.chmod(0o644)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "inventory",
        choices=("source", "dist"),
        help="source tree or built distribution artifacts",
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
    )
    arguments = parser.parse_args()
    root = arguments.root.expanduser().resolve()
    if arguments.inventory == "source":
        write_inventory(root, root / "SHA256SUMS", source_files(root))
    else:
        files = distribution_files(root)
        if not files:
            parser.error("dist contains no wheel or source archive")
        write_inventory(
            root / "dist",
            root / "dist" / "SHA256SUMS",
            files,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

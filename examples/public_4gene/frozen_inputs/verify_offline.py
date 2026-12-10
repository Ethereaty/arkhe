#!/usr/bin/env python3
"""Verify package checksums and a relocated, network-disabled offline rebuild.

Use --output to choose a new evidence directory outside this package. The test
copies only frozen source records, the accession table and the builder into a
relocated directory. No prebuilt analysis input is available to that builder.
"""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys


HERE = Path(__file__).resolve().parent
REBUILT_FILES = (
    "accessions.tsv", "manifest.json", "record_qc.tsv",
    "inputs/COI.fasta", "inputs/16S.fasta", "inputs/18S.fasta", "inputs/28S.fasta",
    "raw_features/COI.fasta", "raw_features/COI.translation.fasta",
    "raw_features/16S.fasta", "raw_features/18S.fasta", "raw_features/28S.fasta",
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    if output == HERE or HERE in output.parents:
        parser.error("--output must be outside this frozen package")
    if output.exists():
        parser.error("--output must name a new directory; existing evidence is not overwritten")

    entries = {}
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        expected, relative = line.split("  ", 1)
        target = (HERE / relative).resolve()
        if HERE not in target.parents or relative in entries:
            raise ValueError(f"Invalid or duplicate checksum path: {relative}")
        if digest(target) != expected:
            raise ValueError(f"Package checksum mismatch: {relative}")
        entries[relative] = expected
    actual_files = {
        path.relative_to(HERE).as_posix() for path in HERE.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS" and "__pycache__" not in path.parts
    }
    if set(entries) != actual_files:
        raise ValueError("Package checksum inventory does not match its files")

    output.mkdir(parents=True)
    relocated = output / "relocated public source"
    relocated.mkdir()
    for name in ("build_public_demo.py", "accessions.tsv"):
        shutil.copyfile(HERE / name, relocated / name)
    shutil.copytree(HERE / "source_records", relocated / "source_records")
    rebuilt = output / "rebuilt outputs"
    # Python audit hooks reject socket operations, subprocesses and attempts to
    # read data from the original source tree. -E ignores PYTHONPATH; the
    # harness also removes the current directory from the import search path.
    # Installed dependencies (including user-site packages) are still required.
    harness = """
import os, pathlib, runpy, sys
sys.path = [item for item in sys.path if item]
original = pathlib.Path(sys.argv[1]).resolve()
script = pathlib.Path(sys.argv[2]).resolve()
output = sys.argv[3]
def deny_external_access(event, args):
    if event.startswith('socket.') or event in ('subprocess.Popen', 'os.system'):
        raise RuntimeError('Offline verification forbids network and subprocess access')
    if event == 'open' and isinstance(args[0], (str, bytes, os.PathLike)):
        candidate = pathlib.Path(os.fsdecode(args[0])).resolve()
        if candidate == original or original in candidate.parents:
            raise RuntimeError('Offline verification forbids original package access')
sys.addaudithook(deny_external_access)
sys.argv = [str(script), '--output', output]
runpy.run_path(str(script), run_name='__main__')
"""
    result = subprocess.run(
        [sys.executable, "-E", "-B", "-c", harness, str(HERE),
         str(relocated / "build_public_demo.py"), str(rebuilt)],
        cwd=relocated, text=True, capture_output=True, check=False,
    )
    (output / "builder.stdout.txt").write_text(result.stdout)
    (output / "builder.stderr.txt").write_text(result.stderr)
    if result.returncode:
        raise RuntimeError(f"Offline builder failed ({result.returncode}): {result.stderr}")
    comparisons = {
        name: {"expected_sha256": digest(HERE / name),
               "rebuilt_sha256": digest(rebuilt / name)}
        for name in REBUILT_FILES
    }
    mismatches = [name for name, item in comparisons.items()
                  if item["expected_sha256"] != item["rebuilt_sha256"]]
    report = {
        "status": "PASS" if not mismatches else "FAIL",
        "package_files_checksum_verified": len(entries),
        "offline_rebuild_files_compared": len(comparisons),
        "offline_rebuild_files_identical": len(comparisons) - len(mismatches),
        "source_records_relocated": True,
        "original_package_reads_blocked": True,
        "network_and_subprocess_audit_events_blocked": True,
        "cross_machine_verification": False,
        "phylogenetic_inference_verified": False,
        "comparisons": comparisons,
        "mismatches": mismatches,
    }
    (output / "portability_results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    if mismatches:
        raise ValueError(f"Rebuilt bytes differ: {', '.join(mismatches)}")


if __name__ == "__main__":
    main()

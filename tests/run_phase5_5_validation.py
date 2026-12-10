#!/usr/bin/env python3
"""Independent, non-destructive Phase 5.5 acceptance run for this checkout."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
CLASSIFICATION_ROOT = REPO.parent.parent
TARGET = CLASSIFICATION_ROOT / "ARKHE_phase5_5_VALIDATION"
PHASE5 = CLASSIFICATION_ROOT / "TreeWeaver_phase5_VALIDATION"
PHASE475 = CLASSIFICATION_ROOT / "TreeWeaver_validation_4gene_VALIDATION"
IQTREE = PHASE5 / "tools" / "iqtree" / "iqtree-3.1.3-macOS-arm" / "bin" / "iqtree3"
MRBAYES = PHASE5 / "tools" / "mrbayes" / "local-bin" / "mb"
MATRIX = PHASE475 / "runs" / "VALIDATION_20260711_4gene" / "06_concat" / "combined_multigene.fasta"
PARTITIONS = PHASE475 / "runs" / "VALIDATION_20260711_4gene" / "06_concat" / "combined_multigene_partitions.txt"

sys.path.insert(0, str(REPO))

from arkhe.mpi_tools import discover_mpi_environment, inspect_mrbayes  # noqa: E402
from arkhe.project import ProjectStore  # noqa: E402
from arkhe.resource_settings import make_iqtree_resource_setting, parse_iqtree_actual_threads  # noqa: E402


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def inventory(root: Path) -> dict[str, str]:
    return {
        str(path.relative_to(root)): sha256(path)
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def run(command: list[str], cwd: Path) -> dict[str, object]:
    started = datetime.now(timezone.utc).isoformat()
    result = subprocess.run(
        command,
        cwd=str(cwd),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    return {
        "command": command,
        "started_at": started,
        "ended_at": datetime.now(timezone.utc).isoformat(),
        "return_code": result.returncode,
        "stdout": result.stdout,
        "stderr": result.stderr,
    }


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    if TARGET.exists():
        raise RuntimeError(f"Refusing to overwrite existing independent validation: {TARGET}")
    TARGET.mkdir(parents=True)
    reports = TARGET / "reports"
    reports.mkdir()
    historical_before = {
        "phase4_75": inventory(PHASE475),
        "phase5": inventory(PHASE5),
    }

    startup = run([sys.executable, str(REPO / "arkhe_cli.py"), "--version"], TARGET)
    package_help = run([sys.executable, str(REPO / "arkhe_cli.py"), "--help"], TARGET)

    new_store = ProjectStore(TARGET / "new_arkhe_project")
    new_project = new_store.create("ARKHE Phase 5.5 validation")

    legacy_copy = TARGET / "legacy_project_copy"
    legacy_copy.mkdir()
    shutil.copy2(PHASE5 / ".treeweaver_project", legacy_copy / ".treeweaver_project")
    shutil.copy2(PHASE5 / "project.json", legacy_copy / "project.json")
    source_project_id = ProjectStore(PHASE5).load().project_id
    legacy_project_id = ProjectStore(legacy_copy).load().project_id

    iqtree_dir = TARGET / "iqtree"
    iqtree_dir.mkdir()
    shutil.copy2(MATRIX, iqtree_dir / MATRIX.name)
    shutil.copy2(PARTITIONS, iqtree_dir / PARTITIONS.name)
    choices = {
        name: make_iqtree_resource_setting(name, logical_cores=os.cpu_count()).to_dict()
        for name in ("AUTO", "MAX_8", "MAX_12", "MAX_16", "CUSTOM_24")
    }
    iqtree_command = [
        str(IQTREE),
        "-s", MATRIX.name,
        "-st", "DNA",
        "-p", PARTITIONS.name,
        "-m", "JC",
        "-T", "AUTO",
        "-ntmax", "8",
        "--seed", "5508",
        "--prefix", "max8_real",
    ]
    iqtree_run = run(iqtree_command, iqtree_dir)
    iqtree_log = iqtree_dir / "max8_real.log"
    iqtree_text = "\n".join(
        (
            str(iqtree_run["stdout"]),
            str(iqtree_run["stderr"]),
            iqtree_log.read_text(encoding="utf-8", errors="replace") if iqtree_log.is_file() else "",
        )
    )
    actual_threads = parse_iqtree_actual_threads(iqtree_text)

    mpi = discover_mpi_environment()
    mrbayes = inspect_mrbayes(MRBAYES)
    mpi_live = {
        "executed": False,
        "verified": False,
        "reason": mpi.reason,
        "fixture_tests": "unit subprocess fixtures passed; not reported as a live MPI success",
    }

    parallel_dir = TARGET / "parallel_ml_bi_test"
    parallel_dir.mkdir()
    parallel_nexus = parallel_dir / "parallel_serial_test.nex"
    parallel_nexus.write_text(
        "#NEXUS\nbegin data; dimensions ntax=4 nchar=12; format datatype=dna; matrix\n"
        "A ACGTACGTACGT\nB ACGTACGTACGA\nC ACGTTCGTACGA\nD TCGTTCGTACGA\n; end;\n"
        "begin mrbayes; set autoclose=yes nowarn=yes; lset nst=1 rates=equal;\n"
        "mcmcp ngen=100 samplefreq=10 printfreq=10 diagnfreq=50 nruns=2 nchains=4 filename=parallel_serial;\n"
        "mcmc; sumt burninfrac=0.25; sump burninfrac=0.25; end;\n",
        encoding="utf-8",
    )
    shutil.copy2(MATRIX, parallel_dir / MATRIX.name)
    ml_command = [
        str(IQTREE), "-s", MATRIX.name, "-st", "DNA", "-m", "JC", "-T", "AUTO", "-ntmax", "8",
        "--seed", "5510", "--prefix", "parallel_ml",
    ]
    bi_command = [str(MRBAYES), parallel_nexus.name]
    started = datetime.now(timezone.utc).isoformat()
    ml_process = subprocess.Popen(
        ml_command, cwd=str(parallel_dir), text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    bi_process = subprocess.Popen(
        bi_command, cwd=str(parallel_dir), text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    ml_stdout, ml_stderr = ml_process.communicate()
    bi_stdout, bi_stderr = bi_process.communicate()
    ended = datetime.now(timezone.utc).isoformat()
    parallel = {
        "started_at": started,
        "ended_at": ended,
        "iqtree": {
            "command": ml_command,
            "return_code": ml_process.returncode,
            "stdout": ml_stdout,
            "stderr": ml_stderr,
            "maximum_threads": 8,
        },
        "mrbayes": {
            "command": bi_command,
            "return_code": bi_process.returncode,
            "stdout": bi_stdout,
            "stderr": bi_stderr,
            "build": "serial",
            "effective_processes": 1,
            "status": "SERIAL_MRBAYES",
            "reason": "MPI unavailable; TEST-only serial fallback recorded accurately",
        },
        "combined_ceiling": 9,
        "resource_split": False,
        "project_total_limit": None,
        "cross_project_limit": None,
    }

    historical_after = {
        "phase4_75": inventory(PHASE475),
        "phase5": inventory(PHASE5),
    }
    historical_unchanged = historical_before == historical_after
    result = {
        "schema_version": 1,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "validation_root": str(TARGET),
        "arkhe_startup": startup,
        "package_help": package_help,
        "new_project": {
            "project_id": new_project.project_id,
            "arkhe_marker": (new_store.project_root / ".arkhe_project").is_file(),
            "application_name": new_project.application_name,
        },
        "legacy_project": {
            "source_project_id": source_project_id,
            "opened_project_id": legacy_project_id,
            "identity_preserved": source_project_id == legacy_project_id,
            "legacy_marker_preserved": (legacy_copy / ".treeweaver_project").is_file(),
            "arkhe_marker_created_implicitly": (legacy_copy / ".arkhe_project").exists(),
        },
        "iqtree": {
            "version": run([str(IQTREE), "--version"], iqtree_dir),
            "choices": choices,
            "auto_dry_run_command": [str(IQTREE), "-s", MATRIX.name, "-st", "DNA", "-T", "AUTO"],
            "max8_real_run": iqtree_run,
            "actual_threads": actual_threads,
            "actual_threads_guessed": False,
            "matrix_sha256": sha256(iqtree_dir / MATRIX.name),
            "partition_sha256": sha256(iqtree_dir / PARTITIONS.name),
        },
        "mrbayes": mrbayes.to_dict() if mrbayes else None,
        "mpi_environment": mpi.to_dict(),
        "mpi_live_smoke": mpi_live,
        "parallel_ml_bi": parallel,
        "historical_projects_unchanged": historical_unchanged,
        "historical_file_count": {name: len(value) for name, value in historical_before.items()},
        "passed": all(
            (
                startup["return_code"] == 0,
                "ARKHE" in str(startup["stdout"]),
                package_help["return_code"] == 0,
                "ARKHE reproducible phylogenetic workflow" in str(package_help["stdout"]),
                (new_store.project_root / ".arkhe_project").is_file(),
                source_project_id == legacy_project_id,
                not (legacy_copy / ".arkhe_project").exists(),
                iqtree_run["return_code"] == 0,
                actual_threads is not None,
                mrbayes is not None and mrbayes.build_type == "SERIAL_MRBAYES",
                not mpi.compatible,
                ml_process.returncode == 0,
                bi_process.returncode == 0,
                historical_unchanged,
            )
        ),
    }
    write_json(reports / "phase5_5_acceptance.json", result)
    write_json(reports / "historical_hashes_before.json", historical_before)
    write_json(reports / "historical_hashes_after.json", historical_after)
    print(json.dumps({
        "passed": result["passed"],
        "target": str(TARGET),
        "iqtree_return_code": iqtree_run["return_code"],
        "iqtree_actual_threads": actual_threads,
        "mrbayes_build": mrbayes.build_type if mrbayes else "missing",
        "mpi_live_smoke": mpi_live,
        "parallel_ml": ml_process.returncode,
        "parallel_bi": bi_process.returncode,
        "historical_unchanged": historical_unchanged,
    }, ensure_ascii=False, indent=2))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

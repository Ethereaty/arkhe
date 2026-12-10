"""Fail-closed validation and command preparation for MrBayes continuation."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

from .artifact_registry import sha256_file
from .project import read_json_object, write_json_atomic


class MrBayesContinueError(RuntimeError):
    pass


@dataclass(frozen=True)
class ContinueCandidate:
    run_id: str
    nexus_path: Path
    checkpoint_path: Path
    current_generation: int
    last_saved_generation: int
    asdsf: float | None
    average_psrf: float | None
    minimum_ess: float | None
    nruns: int
    nchains: int
    model_fingerprint: str


def discover_continue_candidate(run_dir: str | Path) -> ContinueCandidate | None:
    run = Path(run_dir).expanduser().resolve()
    manifest_path = run / "mrbayes_continue_manifest.json"
    if not manifest_path.is_file():
        return None
    document = read_json_object(manifest_path)
    nexus = (run / str(document.get("nexus_path") or "")).resolve()
    checkpoint = (run / str(document.get("checkpoint_path") or "")).resolve()
    try:
        nexus.relative_to(run)
        checkpoint.relative_to(run)
    except ValueError:
        return None
    if not nexus.is_file() or not checkpoint.is_file() or checkpoint.stat().st_size == 0:
        return None
    if checkpoint.name != nexus.name + ".ckp":
        return None
    matrix = (run / str(document.get("matrix_path") or "")).resolve()
    partition = (run / str(document.get("partition_path") or "")).resolve()
    if not matrix.is_file() or not partition.is_file():
        return None
    expected_hashes = document.get("hashes")
    if not isinstance(expected_hashes, dict):
        return None
    actual = {
        "matrix": sha256_file(matrix),
        "partition": sha256_file(partition),
        "nexus": sha256_file(nexus),
        "checkpoint": sha256_file(checkpoint),
    }
    if any(str(expected_hashes.get(key) or "") != value for key, value in actual.items()):
        return None
    if str(document.get("random_run_identity") or "").strip() == "":
        return None
    try:
        return ContinueCandidate(
            run_id=run.name,
            nexus_path=nexus,
            checkpoint_path=checkpoint,
            current_generation=int(document["current_generation"]),
            last_saved_generation=int(document["last_saved_generation"]),
            asdsf=float(document["asdsf"]) if document.get("asdsf") is not None else None,
            average_psrf=float(document["average_psrf"]) if document.get("average_psrf") is not None else None,
            minimum_ess=float(document["minimum_ess"]) if document.get("minimum_ess") is not None else None,
            nruns=int(document["nruns"]),
            nchains=int(document["nchains"]),
            model_fingerprint=str(document["model_fingerprint"]),
        )
    except (KeyError, TypeError, ValueError):
        return None


def write_continue_nexus(
    candidate: ContinueCandidate,
    additional_generations: int,
    *,
    expected_nruns: int,
    expected_nchains: int,
    expected_model_fingerprint: str,
) -> Path:
    if additional_generations <= 0:
        raise MrBayesContinueError("Additional generations must be positive")
    if candidate.nruns != expected_nruns or candidate.nchains != expected_nchains:
        raise MrBayesContinueError("nruns/nchains do not match the original run")
    if candidate.model_fingerprint != expected_model_fingerprint:
        raise MrBayesContinueError("Partition/model fingerprint changed; continuation refused")
    text = candidate.nexus_path.read_text(encoding="utf-8", errors="replace")
    updated, count = re.subn(
        r"(?is)(\bmcmcp\b[^;]*\bngen\s*=\s*)\d+",
        rf"\g<1>{additional_generations}",
        text,
        count=1,
    )
    if count != 1:
        raise MrBayesContinueError("Original NEXUS has no unique mcmcp ngen setting")
    mcmcp_match = re.search(r"(?is)\bmcmcp\b([^;]*);", updated)
    if mcmcp_match is None:
        raise MrBayesContinueError("Original NEXUS has no mcmcp command")
    if re.search(r"(?i)\bfilename\s*=", mcmcp_match.group(1)):
        updated = re.sub(
            r"(?is)(\bmcmcp\b[^;]*\bfilename\s*=\s*)\S+",
            rf"\g<1>{candidate.nexus_path.name}",
            updated,
            count=1,
        )
    else:
        updated = re.sub(
            r"(?is)\bmcmcp\b",
            f"mcmcp filename={candidate.nexus_path.name}",
            updated,
            count=1,
        )
    updated, count = re.subn(r"(?is)\bmcmc\s*;", "mcmc append=yes;", updated, count=1)
    if count != 1:
        raise MrBayesContinueError("Original NEXUS has no unique mcmc command")
    output = candidate.nexus_path.parent / f"{candidate.nexus_path.stem}.continue_{additional_generations}.nex"
    output.write_text(updated, encoding="utf-8")
    write_json_atomic(
        output.with_suffix(".continue.json"),
        {
            "schema_version": 1,
            "source_run_id": candidate.run_id,
            "source_nexus": str(candidate.nexus_path),
            "checkpoint": str(candidate.checkpoint_path),
            "additional_generations": additional_generations,
            "target_total_generations": candidate.current_generation + additional_generations,
            "official_mechanism": "mcmc append=yes",
            "nruns": candidate.nruns,
            "nchains": candidate.nchains,
            "model_fingerprint": candidate.model_fingerprint,
        },
    )
    return output

"""Publication-oriented, actual-value summaries for one completed phase 5 run."""

from __future__ import annotations

import csv
from datetime import datetime
import hashlib
import html
import json
import re
from pathlib import Path
from typing import Any, Iterable, Mapping

from .provider_attempt import reported_seed
from .project import ProjectStore, read_json_object, write_json_atomic
from .project_scope import ProjectScope
from .workflow_schema import ResolvedWorkflow
from .resource_settings import parse_iqtree_actual_threads
from .mrbayes_diagnostics import parse_mrbayes_diagnostics


NOT_REPORTED_EN = "not reported by software; see raw log"
NOT_REPORTED_ZH = "软件未报告；请查看原始日志"


def _read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _duration_seconds(started: object, ended: object) -> float | None:
    started_text = str(started)
    ended_text = str(ended)
    try:
        start = datetime.fromisoformat(started_text)
        end = datetime.fromisoformat(ended_text)
    except (TypeError, ValueError):
        return None
    duration = max(0.0, (end - start).total_seconds())
    if (
        duration == 0.0
        and "." not in started_text
        and "." not in ended_text
    ):
        # Older ARKHE manifests used whole-second timestamps.  A zero result
        # therefore means "shorter than the timestamp resolution", not a
        # scientifically defensible measured duration.
        return None
    return duration


def _last_command(
    commands: Iterable[object],
    tool_name: str,
) -> dict[str, Any]:
    matches = [
        dict(item)
        for item in commands
        if isinstance(item, dict) and str(item.get("tool") or "") == tool_name
    ]
    return matches[-1] if matches else {}


def _command_argv(command: Mapping[str, Any]) -> list[str]:
    value = command.get("argv")
    return [str(item) for item in value] if isinstance(value, list) else []


def _argv_value(argv: list[str], *options: str) -> str | None:
    for option in options:
        if option not in argv:
            continue
        index = argv.index(option)
        if index + 1 < len(argv):
            return argv[index + 1]
    return None


def _numeric_value(value: str | None) -> int | float | str | None:
    if value is None:
        return None
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return value


def _mrbayes_nexus_parameters(run: Path) -> dict[str, object]:
    candidates = (
        run / "08_mrbayes" / "combined_multigene_for_BI_checked.nex",
        run / "08_mrbayes" / "combined_multigene_for_BI.nex",
    )
    text = next((_read(path) for path in candidates if path.is_file()), "")
    values: dict[str, object] = {}
    for key in (
        "ngen",
        "nruns",
        "nchains",
        "samplefreq",
        "printfreq",
        "diagnfreq",
        "checkpointfreq",
    ):
        match = re.search(
            rf"\b{re.escape(key)}\s*=\s*([0-9.]+)",
            text,
            flags=re.IGNORECASE,
        )
        if match:
            values[key] = _numeric_value(match.group(1))
    burnin_match = re.search(
        r"\b(?:sump|sumt)\b[^;]*\bburnin\s*=\s*(\d+)",
        text,
        flags=re.IGNORECASE,
    )
    if burnin_match:
        burnin_samples = int(burnin_match.group(1))
        values["burnin_samples"] = burnin_samples
        ngen = values.get("ngen")
        samplefreq = values.get("samplefreq")
        if isinstance(ngen, int) and isinstance(samplefreq, int) and samplefreq:
            sample_count = ngen // samplefreq
            values["sample_count_per_run"] = sample_count
            if sample_count:
                values["burnin_fraction"] = burnin_samples / sample_count
    return values


def _actual_execution_parameters(
    run: Path,
    commands: list[object],
    actual: Mapping[str, Any],
) -> dict[str, object]:
    iqtree_command = _last_command(commands, "IQ-TREE")
    iqtree_argv = _command_argv(iqtree_command)
    mrbayes_command = _last_command(commands, "MrBayes")
    mrbayes_argv = _command_argv(mrbayes_command)
    model_command = _last_command(commands, "IQ-TREE ModelFinder for MrBayes")
    mpi_processes = _argv_value(mrbayes_argv, "-np", "-n")
    return {
        "mafft": {
            "strategy": actual.get("mafft_actual_strategy"),
            "commands": [
                str(item.get("command") or "")
                for item in commands
                if isinstance(item, dict)
                and str(item.get("tool") or "").startswith("MAFFT")
            ],
        },
        "clipkit": {
            "commands": [
                str(item.get("command") or "")
                for item in commands
                if isinstance(item, dict)
                and str(item.get("tool") or "") == "ClipKIT"
            ],
        },
        "iqtree": {
            "command": iqtree_command.get("command"),
            "sequence_type": _argv_value(iqtree_argv, "-st"),
            "partition_file": _argv_value(iqtree_argv, "-p", "-q"),
            "requested_model": _argv_value(iqtree_argv, "-m"),
            "final_model": actual.get("iqtree_final_model"),
            "bootstrap_replicates": _numeric_value(
                _argv_value(iqtree_argv, "-B", "-bb")
            ),
            "sh_alrt_replicates": _numeric_value(
                _argv_value(iqtree_argv, "-alrt")
            ),
            "actual_threads": actual.get("iqtree_actual_threads"),
            "command_threads": _numeric_value(
                _argv_value(iqtree_argv, "-T", "-nt")
            ),
            "reported_seed": actual.get("iqtree_reported_seed"),
            "command_seed": _numeric_value(
                _argv_value(iqtree_argv, "--seed", "-seed")
            ),
        },
        "mrbayes_model_preparation": {
            "command": model_command.get("command"),
        },
        "mrbayes": {
            "command": mrbayes_command.get("command"),
            "mpi_processes": _numeric_value(mpi_processes),
            **_mrbayes_nexus_parameters(run),
            "partition_models": actual.get("mrbayes_partition_models"),
        },
    }


def _fasta_stats(path: Path) -> dict[str, object]:
    sequences: list[str] = []
    current: list[str] = []
    for raw in _read(path).splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        sequences.append("".join(current))
    lengths = [len(sequence) for sequence in sequences]
    return {
        "path": str(path),
        "sequence_count": len(sequences),
        "minimum_length": min(lengths) if lengths else 0,
        "maximum_length": max(lengths) if lengths else 0,
        "equal_length": len(set(lengths)) <= 1,
        "alignment_length": lengths[0] if lengths and len(set(lengths)) == 1 else None,
        "missing_or_gap_fraction": (
            sum(
                character in {"-", "?", "N", "n"}
                for sequence in sequences
                for character in sequence
            )
            / sum(lengths)
            if sum(lengths)
            else None
        ),
    }


def _read_tsv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _accession_sample_gene_map(
    project_root: Path,
) -> tuple[list[dict[str, str]], list[str]]:
    """Merge requested accession assignments with downloaded-record metadata."""
    requested_candidates = (
        project_root / "input" / "accessions" / "accessions.original.txt",
        project_root / "input" / "accessions" / "accessions.original.tsv",
    )
    metadata_candidates = (
        project_root / "input" / "metadata" / "accession_metadata.tsv",
        project_root / "input" / "metadata" / "accession_lookup.tsv",
        project_root / "input" / "metadata" / "feature_extraction.tsv",
    )
    requested_path = next(
        (path for path in requested_candidates if path.is_file()),
        None,
    )
    metadata_path = next(
        (path for path in metadata_candidates if path.is_file()),
        None,
    )
    requested = _read_tsv_rows(requested_path) if requested_path else []
    metadata = _read_tsv_rows(metadata_path) if metadata_path else []
    metadata_by_accession = {
        str(row.get("accession") or row.get("accession_version") or ""): row
        for row in metadata
        if row.get("accession") or row.get("accession_version")
    }
    source_rows = requested or metadata
    merged: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for source in source_rows:
        accession = str(
            source.get("accession")
            or source.get("accession_version")
            or ""
        )
        downloaded = metadata_by_accession.get(accession, {})
        expected_gene = str(
            source.get("expected_gene")
            or source.get("recognized_gene")
            or ""
        )
        recognized_gene = str(
            downloaded.get("recognized_gene")
            or source.get("recognized_gene")
            or ""
        )
        taxon_id = str(source.get("taxon_id") or "")
        identity = (accession, taxon_id, expected_gene or recognized_gene)
        if identity in seen:
            continue
        seen.add(identity)
        merged.append(
            {
                "accession": accession,
                "accession_version": str(
                    downloaded.get("accession_version")
                    or source.get("accession_version")
                    or accession
                ),
                "taxon_id": taxon_id,
                "display_name": str(
                    source.get("display_name")
                    or downloaded.get("species")
                    or source.get("species")
                    or ""
                ),
                "expected_gene": expected_gene,
                "recognized_gene": recognized_gene,
                "role": str(
                    source.get("role")
                    or downloaded.get("requested_role")
                    or downloaded.get("suggested_role")
                    or ""
                ),
                "extracted_length": str(
                    downloaded.get("extracted_length")
                    or source.get("extracted_length")
                    or ""
                ),
                "final_status": str(
                    downloaded.get("final_status")
                    or source.get("final_status")
                    or ""
                ),
                "warning": str(
                    downloaded.get("warning")
                    or source.get("warning")
                    or ""
                ),
                "notes": str(source.get("notes") or ""),
            }
        )
    sources = [
        path.relative_to(project_root).as_posix()
        for path in (requested_path, metadata_path)
        if path is not None
    ]
    return merged, sources


def _first(pattern: str, texts: Iterable[str], default: str = NOT_REPORTED_EN) -> str:
    for text in texts:
        match = re.search(pattern, text, flags=re.IGNORECASE | re.MULTILINE)
        if match:
            return " ".join(match.group(1).strip().split())
    return default


def parse_actual_results(run_dir: str | Path) -> dict[str, Any]:
    run = Path(run_dir).expanduser().resolve()
    mafft_logs = [_read(path) for path in sorted((run / "02_mafft").glob("*.log"))]
    iqtree_files = [_read(path) for path in sorted((run / "07_iqtree").glob("*.iqtree"))]
    iqtree_logs = [_read(path) for path in sorted((run / "07_iqtree").glob("*.log"))]
    iqtree_text = "\n".join(iqtree_files + iqtree_logs)
    actual_threads = parse_iqtree_actual_threads(iqtree_text)
    if actual_threads is None and "single-core version" in iqtree_text.casefold():
        actual_threads = 1
    model_record_path = run / "08_mrbayes" / "model_preparation" / "mrbayes_model_mapping.json"
    model_record = read_json_object(model_record_path) if model_record_path.is_file() else {}
    status_path = run / "status.json"
    status = read_json_object(status_path) if status_path.is_file() else {}
    convergence = status.get("mcmc_convergence", {})
    if not isinstance(convergence, dict):
        convergence = {}
    mrbayes_dir = run / "08_mrbayes"
    if (
        str(convergence.get("state") or "not_assessed") == "not_assessed"
        and mrbayes_dir.is_dir()
        and any(mrbayes_dir.glob("*.pstat"))
    ):
        convergence = parse_mrbayes_diagnostics(
            [
                mrbayes_dir / "BI_log.txt",
                mrbayes_dir / "parallel.stdout.log",
                *sorted(mrbayes_dir.glob("*.pstat")),
                *sorted(mrbayes_dir.glob("*.vstat")),
            ]
        )
    metrics = convergence.get("metrics", {})
    if not isinstance(metrics, dict):
        metrics = {}
    matrix_path = run / "06_concat" / "combined_multigene.fasta"
    matrix_stats = _fasta_stats(matrix_path) if matrix_path.is_file() else None
    partition_path = run / "06_concat" / "combined_multigene_partitions.txt"
    partition_definitions = [
        line.strip()
        for line in _read(partition_path).splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    return {
        "mafft_actual_strategy": _first(
            r"(?:strategy|progressive method|FFT-NS-[12]|L-INS-i|G-INS-i|E-INS-i)\s*[:=]?\s*([^\n]+)",
            mafft_logs,
        ),
        "iqtree_final_model": _first(
            r"Best-fit model according to BIC:\s*([^\s]+)",
            iqtree_files + iqtree_logs,
        ),
        "iqtree_partition_scheme": _first(
            r"Best-fit partitioning scheme[^:]*:\s*([^\n]+)",
            iqtree_files + iqtree_logs,
        ),
        "iqtree_partition_merge": _first(
            r"(?:Merged partition|Partition scheme)\s*[:=]\s*([^\n]+)",
            iqtree_files + iqtree_logs,
        ),
        "iqtree_actual_threads": actual_threads,
        "iqtree_reported_seed": reported_seed(iqtree_text),
        "mrbayes_partition_models": dict(model_record.get("partition_models", {}))
        if isinstance(model_record.get("partition_models"), dict)
        else {},
        "mcmc_state": str(convergence.get("state") or "not_assessed"),
        "asdsf": metrics.get("ASDSF"),
        "average_psrf": metrics.get("average_PSRF"),
        "maximum_psrf": metrics.get("maximum_PSRF"),
        "minimum_ess": metrics.get("minimum_ESS"),
        "average_ess": metrics.get("average_ESS"),
        "concatenated_matrix": matrix_stats,
        "partition_definitions": partition_definitions,
    }


def _write_tsv(
    path: Path,
    fieldnames: tuple[str, ...],
    rows: Iterable[Mapping[str, object]],
    *,
    scope: ProjectScope,
) -> Path:
    path = scope.require(path, purpose="publication report table")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})
    return path


def combined_reliability(document, *, requires_bi=False):
    """Reduce independent assessments; topology agreement cannot validate sampling."""
    base = document.get("bi_assessment", document.get("analysis_reliability", {}))
    merge = document.get("support_merge", {})
    convergence = document.get("mcmc_convergence", {})
    states = [s.get("state") for s in (base, merge) if isinstance(s, dict)]
    mcmc = convergence.get("state") if isinstance(convergence, dict) else None
    reasons = [str(reason) for s in (base, merge, convergence) if isinstance(s, dict)
               for reason in s.get("reasons", ())]
    if "unreliable" in states or mcmc == "not_converged":
        state = "unreliable"
        if mcmc == "not_converged":
            reasons.append("MrBayes sampling did not converge.")
    elif (requires_bi or merge or mcmc not in (None, "not_assessed")) and mcmc != "converged":
        state = "indeterminate"
        reasons.append("MrBayes convergence is unverified.")
    elif "indeterminate" in states:
        state = "indeterminate"
    elif "warning" in states:
        state = "warning"
    elif "reliable" in states:
        state = "reliable"
    else:
        state = "not_assessed"
    return {"state": state, "reasons": list(dict.fromkeys(reasons))}


def _result_status(workflow: ResolvedWorkflow, actual: Mapping[str, Any], overall: str) -> tuple[str, bool]:
    label = workflow.source.result_label
    has_mrbayes = "mrbayes" in workflow.steps
    converged = str(actual.get("mcmc_state")) == "converged"
    if label == "TEST":
        return "TEST", False
    if label == "FORMAL_CANDIDATE" and overall == "COMPLETED" and (not has_mrbayes or converged):
        return "FORMAL_COMPLETE", True
    if label == "FORMAL_CANDIDATE" and has_mrbayes and not converged:
        return "FORMAL_EXECUTION_COMPLETED_BUT_MCMC_NOT_CONVERGED", False
    return label, label not in {"TEST", "EXPLORATORY", "CUSTOM"}


def _technical_execution_state(
    execution: Mapping[str, Any],
    workflow: ResolvedWorkflow,
) -> str:
    """Resolve technical completion while the final report is being written."""
    overall = str(execution.get("overall_state") or "unknown")
    if overall in {"COMPLETED", "COMPLETED_WITH_WARNINGS"}:
        return overall
    records = execution.get("steps", {})
    if not isinstance(records, dict):
        return "INCOMPLETE"
    scientific_states = [
        str(record.get("state") or "")
        for step in workflow.steps
        if step != "final_report"
        for record in (records.get(step),)
        if isinstance(record, dict)
    ]
    if len(scientific_states) != len(
        [step for step in workflow.steps if step != "final_report"]
    ):
        return "INCOMPLETE"
    allowed = {"COMPLETED", "COMPLETED_WITH_WARNINGS", "SKIPPED"}
    if not all(state in allowed for state in scientific_states):
        return "INCOMPLETE"
    if "COMPLETED_WITH_WARNINGS" in scientific_states:
        return "COMPLETED_WITH_WARNINGS"
    return "COMPLETED"


def generate_publication_reports(
    store: ProjectStore,
    run_dir: str | Path,
    workflow: ResolvedWorkflow,
) -> dict[str, Path]:
    scope = ProjectScope(store.project_root)
    run = scope.require(run_dir, purpose="publication report run directory")
    reports = scope.require(run / "reports", purpose="publication report directory")
    report_paths = {
        name: scope.require(reports / filename, purpose=f"publication report {name}")
        for name, filename in {
            "parameters": "parameter_summary.tsv",
            "models": "model_summary.tsv",
            "software_versions": "software_versions.tsv",
            "commands": "command_history.tsv",
            "input_provenance": "input_provenance.tsv",
            "accession_map": "accession_sample_gene_map.tsv",
            "convergence": "convergence_summary.tsv",
            "methods_en": "methods_summary_en.md",
            "methods_zh": "methods_summary_zh.md",
            "warnings": "warnings_summary.md",
            "status": "report_status.json",
            "summary_json": "reproducibility_report.json",
            "summary_md": "reproducibility_report.md",
            "summary_html": "reproducibility_report.html",
        }.items()
    }
    reports.mkdir(parents=True, exist_ok=True)
    manifest_path = scope.require(run / "manifest.json", purpose="run manifest")
    manifest = read_json_object(manifest_path) if manifest_path.is_file() else {}
    execution_path = scope.require(
        run / "workflow_execution_status.json",
        purpose="workflow execution status",
    )
    execution = read_json_object(execution_path) if execution_path.is_file() else {}
    run_status_path = scope.require(
        run / "status.json",
        purpose="run scientific status",
    )
    run_status = (
        read_json_object(run_status_path)
        if run_status_path.is_file()
        else {}
    )
    actual = parse_actual_results(run)
    technical_state = _technical_execution_state(execution, workflow)
    result_status, formal_recommended = _result_status(
        workflow, actual, technical_state
    )
    parameters = dict(workflow.resolved_parameters)
    iqtree = dict(parameters.get("iqtree", {}))
    mrbayes = dict(parameters.get("mrbayes", {}))
    mrbayes_resource = dict(parameters.get("mrbayes_resource", {}))
    resource = dict(parameters.get("resource", {}))
    software = manifest.get("software_versions", {})
    if not isinstance(software, dict):
        software = {}
    commands = manifest.get("commands", [])
    if not isinstance(commands, list):
        commands = []
    actual_execution = _actual_execution_parameters(run, commands, actual)

    seed_info = actual_execution["iqtree"]
    seed_info["requested_seed"] = workflow.source.custom_parameters.get("random_seed")
    seed_info["frozen_seed"] = parameters.get("random_seed")
    # Preserve the legacy command value for readers of the v1 JSON schema.
    seed_info["random_seed"] = seed_info["command_seed"]
    cmd_seed, log_seed = seed_info["command_seed"], seed_info["reported_seed"]
    seed_info["seed_check"] = (
        "unverified" if cmd_seed is None or log_seed is None else
        "match" if cmd_seed == log_seed == seed_info["frozen_seed"] else "mismatch"
    )
    reliability = combined_reliability(
        {**run_status, "mcmc_convergence": {
            **(run_status.get("mcmc_convergence") or {}), "state": actual["mcmc_state"]
        }}, requires_bi="mrbayes" in workflow.steps,
    )
    analysis_reliability_state = reliability["state"].upper()
    if (analysis_reliability_state in {"UNRELIABLE", "INDETERMINATE", "WARNING"}
            or seed_info["seed_check"] == "mismatch"):
        formal_recommended = False
        if result_status == "FORMAL_COMPLETE":
            result_status = "REVIEW_REQUIRED"
    parameter_rows: list[dict[str, object]] = []
    for section_name, values in (
        ("MAFFT", parameters.get("mafft", {})),
        ("ClipKIT", parameters.get("clipkit", {})),
        ("IQ-TREE", iqtree),
        ("MrBayes", mrbayes),
        ("MrBayes resources", mrbayes_resource),
        ("resources", resource),
    ):
        if isinstance(values, dict):
            for key, value in values.items():
                parameter_rows.append({"section": section_name, "parameter": key, "value": json.dumps(value, ensure_ascii=False) if isinstance(value, (dict, list)) else value})
    parameter_rows.extend(
        (
            {"section": "actual", "parameter": "MAFFT strategy", "value": actual["mafft_actual_strategy"]},
            {"section": "actual", "parameter": "IQ-TREE final model", "value": actual["iqtree_final_model"]},
            {"section": "actual", "parameter": "IQ-TREE partition scheme", "value": actual["iqtree_partition_scheme"]},
            {"section": "actual", "parameter": "IQ-TREE actual threads", "value": actual["iqtree_actual_threads"] if actual["iqtree_actual_threads"] is not None else "not explicitly reported by IQ-TREE"},
        )
    )
    for section_name, values in actual_execution.items():
        if not isinstance(values, dict):
            continue
        for key, value in values.items():
            if key == "commands" or (section_name == "iqtree" and key == "random_seed"):
                continue
            parameter_rows.append(
                {
                    "section": f"actual {section_name}",
                    "parameter": key,
                    "value": (
                        json.dumps(value, ensure_ascii=False)
                        if isinstance(value, (dict, list))
                        else value
                    ),
                }
            )
    parameter_path = _write_tsv(
        report_paths["parameters"],
        ("section", "parameter", "value"),
        parameter_rows,
        scope=scope,
    )
    models = actual["mrbayes_partition_models"]
    model_rows = [
        {"analysis": "IQ-TREE", "partition": "final", "requested": iqtree.get("model", ""), "actual": actual["iqtree_final_model"]},
        {"analysis": "IQ-TREE", "partition": "merged_scheme", "requested": "BIC", "actual": actual["iqtree_partition_scheme"]},
        *(
            {"analysis": "MrBayes", "partition": partition, "requested": "IQ-TREE -mset mrbayes", "actual": model}
            for partition, model in models.items()
        ),
    ]
    model_path = _write_tsv(
        report_paths["models"],
        ("analysis", "partition", "requested", "actual"),
        model_rows,
        scope=scope,
    )
    versions_path = _write_tsv(
        report_paths["software_versions"],
        ("software", "version"),
        (
            *({"software": key, "version": value} for key, value in software.items()),
            {"software": "MrBayes build", "version": mrbayes_resource.get("build", "not recorded")},
            {
                "software": "MPI runtime",
                "version": (
                    f"{mrbayes_resource.get('mpi_family')} {mrbayes_resource.get('mpi_version')}"
                    if mrbayes_resource else "not recorded"
                ),
            },
            {
                "software": "MrBayes MPI verification",
                "version": mrbayes_resource.get("mpi_verified", "not recorded"),
            },
        ),
        scope=scope,
    )
    command_path = _write_tsv(
        report_paths["commands"],
        (
            "tool", "command", "random_seed", "started_at", "ended_at", "exit_code",
            "stdout_path", "stderr_path", "warnings",
        ),
        (
            {
                "tool": item.get("tool", ""),
                "command": item.get("command", ""),
                "random_seed": json.dumps(item.get("random_seed"), ensure_ascii=False),
                "started_at": item.get("started_at", ""),
                "ended_at": item.get("ended_at", ""),
                "exit_code": item.get("exit_code", ""),
                "stdout_path": item.get("stdout_path", ""),
                "stderr_path": item.get("stderr_path", ""),
                "warnings": json.dumps(item.get("warnings", []), ensure_ascii=False),
            }
            for item in commands if isinstance(item, dict)
        ),
        scope=scope,
    )
    inputs = manifest.get("input_files", {})
    if not isinstance(inputs, dict):
        inputs = {}
    provenance_path = _write_tsv(
        report_paths["input_provenance"],
        ("path", "sha256", "size"),
        (
            {"path": key, "sha256": value.get("sha256", ""), "size": value.get("size", "")}
            for key, value in inputs.items() if isinstance(value, dict)
        ),
        scope=scope,
    )
    accession_rows, accession_sources = _accession_sample_gene_map(
        store.project_root
    )
    accession_map_path = _write_tsv(
        report_paths["accession_map"],
        (
            "accession",
            "accession_version",
            "taxon_id",
            "display_name",
            "expected_gene",
            "recognized_gene",
            "role",
            "extracted_length",
            "final_status",
            "warning",
            "notes",
        ),
        accession_rows,
        scope=scope,
    )
    convergence_path = _write_tsv(
        report_paths["convergence"],
        ("metric", "value"),
        (
            {"metric": key, "value": actual.get(key)}
            for key in ("mcmc_state", "asdsf", "average_psrf", "maximum_psrf", "minimum_ess", "average_ess")
        ),
        scope=scope,
    )
    methods_en = report_paths["methods_en"]
    methods_zh = report_paths["methods_zh"]
    disclaimer_en = "Draft for researcher verification; do not paste into a manuscript without checking raw logs."
    disclaimer_zh = "这是供研究者核对的方法草稿；未经核对原始日志请勿直接用于论文。"
    methods_en.write_text(
        "\n".join(
            (
                "# ARKHE methods draft",
                "",
                disclaimer_en,
                "",
                f"Run label/status: {workflow.source.result_label} / {result_status}.",
                f"MAFFT requested setting: {dict(parameters.get('mafft', {})).get('preset_id', '')}; actual strategy: {actual['mafft_actual_strategy']}.",
                f"ClipKIT settings: {json.dumps(parameters.get('clipkit', {}), ensure_ascii=False)}.",
                f"IQ-TREE used ModelFinder request {iqtree.get('model', '')}; final model: {actual['iqtree_final_model']}; partition scheme: {actual['iqtree_partition_scheme']}; SH-aLRT={iqtree.get('sh_alrt')}; UFBoot={iqtree.get('ufboot')}; BNNI={iqtree.get('bnni')}; resource choice={resource.get('label')}; maximum threads={resource.get('max_threads')}; system logical cores={resource.get('system_logical_cores')}; actual threads={actual['iqtree_actual_threads'] if actual['iqtree_actual_threads'] is not None else 'not explicitly reported by IQ-TREE'}; command seed={cmd_seed}, reported seed={log_seed}.",
                f"MrBayes parameters: ngen={mrbayes.get('ngen')}, nruns={mrbayes.get('nruns')}, nchains={mrbayes.get('nchains')}, samplefreq={mrbayes.get('samplefreq')}, diagnfreq={mrbayes.get('diagnfreq')}, burninfrac={mrbayes.get('burninfrac')}. Build={mrbayes_resource.get('build')}; effective processes={mrbayes_resource.get('effective_processes')}; MPI runtime={mrbayes_resource.get('mpi_family')} {mrbayes_resource.get('mpi_version')}; MPI verified={mrbayes_resource.get('mpi_verified')}. Per-partition models are listed in model_summary.tsv.",
                f"MCMC diagnostics: ASDSF={actual['asdsf']}, average PSRF={actual['average_psrf']}, maximum PSRF={actual['maximum_psrf']}, minimum ESS={actual['minimum_ess']}; state={actual['mcmc_state']}.",
            )
        ) + "\n",
        encoding="utf-8",
    )
    methods_zh.write_text(
        "\n".join(
            (
                "# ARKHE 方法草稿",
                "",
                disclaimer_zh,
                "",
                f"运行标签/状态：{workflow.source.result_label} / {result_status}。",
                f"MAFFT 请求设置：{dict(parameters.get('mafft', {})).get('preset_id', '')}；实际策略：{actual['mafft_actual_strategy'] if actual['mafft_actual_strategy'] != NOT_REPORTED_EN else NOT_REPORTED_ZH}。",
                f"ClipKIT 设置：{json.dumps(parameters.get('clipkit', {}), ensure_ascii=False)}。",
                f"IQ-TREE 最终模型：{actual['iqtree_final_model']}；最终分区：{actual['iqtree_partition_scheme']}；SH-aLRT={iqtree.get('sh_alrt')}；UFBoot={iqtree.get('ufboot')}；BNNI={iqtree.get('bnni')}；资源档位={resource.get('label')}；最大线程={resource.get('max_threads')}；系统报告逻辑核心={resource.get('system_logical_cores')}；实际线程={actual['iqtree_actual_threads'] if actual['iqtree_actual_threads'] is not None else 'IQ-TREE 未明确报告'}；命令种子={cmd_seed}，程序报告种子={log_seed}。",
                f"MrBayes：ngen={mrbayes.get('ngen')}，nruns={mrbayes.get('nruns')}，nchains={mrbayes.get('nchains')}，samplefreq={mrbayes.get('samplefreq')}，diagnfreq={mrbayes.get('diagnfreq')}，burninfrac={mrbayes.get('burninfrac')}；构建={mrbayes_resource.get('build')}；实际进程={mrbayes_resource.get('effective_processes')}；MPI={mrbayes_resource.get('mpi_family')} {mrbayes_resource.get('mpi_version')}；MPI 已验证={mrbayes_resource.get('mpi_verified')}。各分区模型见 model_summary.tsv。",
                f"MCMC 诊断：ASDSF={actual['asdsf']}，average PSRF={actual['average_psrf']}，maximum PSRF={actual['maximum_psrf']}，minimum ESS={actual['minimum_ess']}；状态={actual['mcmc_state']}。",
            )
        ) + "\n",
        encoding="utf-8",
    )
    warnings = report_paths["warnings"]
    warning_lines = [
        "# Warnings",
        "",
        f"- Result status: {result_status}",
        f"- Recommended as formal result: {'yes' if formal_recommended else 'no'}",
        f"- MCMC convergence: {actual['mcmc_state']}",
        f"- Analysis reliability: {analysis_reliability_state}",
        *(f"- {reason}" for reason in reliability["reasons"]),
        f"- IQ-TREE seed check: {seed_info['seed_check']}",
        "- AUTO values not reported by software are explicitly marked; ARKHE does not guess them.",
        "- All method text requires final researcher verification.",
    ]
    warnings.write_text("\n".join(warning_lines) + "\n", encoding="utf-8")
    execution_steps = execution.get("steps", {})
    if not isinstance(execution_steps, dict):
        execution_steps = {}
    data_qc = run_status.get("data_qc", {})
    if not isinstance(data_qc, dict):
        data_qc = {}
    scientific_qc_state = str(
        data_qc.get("state") or "not_assessed"
    ).upper()
    write_json_atomic(
        report_paths["status"],
        {
            "schema_version": 1,
            "technical_execution": technical_state,
            "scientific_qc": scientific_qc_state,
            "analysis_reliability": analysis_reliability_state,
            "reliability_reasons": reliability["reasons"],
            "support_merge": run_status.get("support_merge", {}),
            "seed_check": seed_info["seed_check"],
            "result_label": workflow.source.result_label,
            "result_status": result_status,
            "formal_recommended": formal_recommended,
            "mcmc_convergence": actual["mcmc_state"],
            "species_delimitation": "NOT_RUN",
        },
    )
    command_records: list[dict[str, object]] = []
    for item in commands:
        if not isinstance(item, dict):
            continue
        duration = _duration_seconds(
            item.get("started_at"),
            item.get("ended_at"),
        )
        command_records.append(
            {
                **dict(item),
                "duration_seconds": duration,
                "duration_status": (
                    "measured"
                    if duration is not None
                    else "not_measurable_from_recorded_timestamps"
                ),
            }
        )
    measured_durations = [
        float(item["duration_seconds"])
        for item in command_records
        if item["duration_seconds"] is not None
    ]
    unmeasured_command_count = sum(
        item["duration_seconds"] is None for item in command_records
    )
    step_timing = [
        {
            "step": step,
            "state": record.get("state"),
            "started_at": record.get("started_at"),
            "ended_at": record.get("ended_at"),
            "duration_seconds": record.get("duration_seconds"),
            "attempts": len(record.get("attempt_history") or ()) + 1,
        }
        for step in workflow.steps
        for record in (execution_steps.get(step),)
        if isinstance(record, dict)
    ]
    timed_steps = [
        item
        for item in step_timing
        if item["step"] != "final_report"
    ]
    recorded_step_seconds = [
        float(item["duration_seconds"])
        for item in timed_steps
        if item["duration_seconds"] is not None
    ]
    step_timing_complete = bool(timed_steps) and all(
        item["duration_seconds"] is not None for item in timed_steps
    )
    step_start_times: list[datetime] = []
    step_end_times: list[datetime] = []
    for item in timed_steps:
        try:
            step_start_times.append(datetime.fromisoformat(str(item["started_at"])))
            step_end_times.append(datetime.fromisoformat(str(item["ended_at"])))
        except (TypeError, ValueError):
            continue
    workflow_wall_clock_seconds = (
        max(
            0.0,
            (max(step_end_times) - min(step_start_times)).total_seconds(),
        )
        if step_start_times and step_end_times
        else None
    )
    alignment_files = sorted(
        {
            *run.glob("02_mafft/*_mafft.fasta"),
            *run.glob("02_mafft/*_codon_aligned.fasta"),
            *run.glob("03_clipkit/*_trimmed.fasta"),
        }
    )
    alignment_statistics = [_fasta_stats(path) for path in alignment_files]
    taxa_path = store.taxon_metadata_path()
    taxa_rows = _read_tsv_rows(taxa_path)
    qc_tables = {
        path.name: _read_tsv_rows(path)
        for path in (
            run / "01_cleaned" / "fasta_qc_report.tsv",
            run / "06_concat" / "gene_coverage.tsv",
            run / "06_concat" / "taxon_missingness.tsv",
            run / "06_concat" / "missing_data.tsv",
        )
        if path.is_file()
    }
    correction_record_paths = sorted(
        path
        for path in run.rglob("*")
        if path.is_file()
        and any(
            token in path.name.casefold()
            for token in (
                "removed",
                "excluded",
                "correction",
                "header_cleaning_map",
                "codon_frames",
                "validation",
            )
        )
    )
    output_index_exclusions = {
        "artifact_index.md": (
            "Lifecycle index finalized after the publication report."
        ),
        "artifact_index.tsv": (
            "Lifecycle index finalized after the publication report."
        ),
        "artifact_registry.json": (
            "Artifact registry finalized after the publication report."
        ),
        "manifest.json": (
            "Run manifest finalized after workflow execution returns."
        ),
        "logs/pipeline.log": (
            "Session log remains append-only across later status and resume checks."
        ),
        "workflow_execution_status.json": (
            "Executor status is finalized immediately after report generation."
        ),
        report_paths["summary_json"].relative_to(run).as_posix(): (
            "Self-referential publication report."
        ),
        report_paths["summary_md"].relative_to(run).as_posix(): (
            "Self-referential publication report."
        ),
        report_paths["summary_html"].relative_to(run).as_posix(): (
            "Self-referential publication report."
        ),
    }
    indexed_outputs = [
        {
            "path": path.relative_to(run).as_posix(),
            "size": path.stat().st_size,
            "sha256": _sha256(path),
        }
        for path in sorted(run.rglob("*"))
        if path.is_file()
        and path.relative_to(run).as_posix() not in output_index_exclusions
    ]
    issue_rows = [
        {
            "step": step,
            "state": record.get("state", ""),
            "message": record.get("message", ""),
            "warnings": list(record.get("warnings") or []),
        }
        for step, record in execution_steps.items()
        if step != "final_report"
        if isinstance(record, dict)
        and (
            str(record.get("state"))
            not in {"COMPLETED", "PENDING", "SKIPPED"}
            or record.get("warnings")
        )
    ]
    for step, record in execution_steps.items():
        if not isinstance(record, dict):
            continue
        for attempt_number, attempt in enumerate(
            record.get("attempt_history") or (),
            start=1,
        ):
            if not isinstance(attempt, dict):
                continue
            if str(attempt.get("state") or "") not in {
                "FAILED",
                "INTERRUPTED",
                "BLOCKED",
                "COMPLETED_WITH_WARNINGS",
            }:
                continue
            issue_rows.append(
                {
                    "step": f"{step} (attempt {attempt_number}, recovered)",
                    "state": attempt.get("state", ""),
                    "message": attempt.get("message", ""),
                    "warnings": list(attempt.get("warnings") or []),
                }
            )
    reproducibility = {
        "schema_version": 1,
        "arkhe_version": software.get("ARKHE")
        or manifest.get("arkhe")
        or "recorded in manifest",
        "project_id": workflow.source.project_id,
        "run_id": workflow.run_id,
        "workflow_id": workflow.source.workflow_id,
        "workflow_name": workflow.source.workflow_name,
        "status": {
            "technical_execution": technical_state,
            "scientific_qc": scientific_qc_state,
            "analysis_reliability": analysis_reliability_state,
            "reliability_reasons": reliability["reasons"],
            "support_merge": run_status.get("support_merge", {}),
            "seed_check": seed_info["seed_check"],
            "result_status": result_status,
            "mcmc_convergence": actual["mcmc_state"],
            "species_delimitation": "NOT_RUN",
            "formal_result_recommended": formal_recommended,
        },
        "inputs": {
            "files": inputs,
            "taxa_file": str(taxa_path),
            "taxa": taxa_rows,
            "accession_mapping_sources": accession_sources,
            "accession_sample_gene_map": accession_rows,
            "genes": list(workflow.source.genes),
            "focal_taxa": list(workflow.source.focal_taxa),
            "biological_outgroups": list(
                workflow.source.biological_outgroups
            ),
        },
        "parameters": parameters,
        "requested_resolved_parameters": parameters,
        "actual_execution_parameters": actual_execution,
        "actual_results": actual,
        "commands": command_records,
        "software_versions": software,
        "alignment_statistics": alignment_statistics,
        "qc_tables": qc_tables,
        "correction_exclusion_validation_records": [
            path.relative_to(run).as_posix()
            for path in correction_record_paths
        ],
        "warnings_failures_interruptions_recovery": issue_rows,
        "timing": {
            "total_external_command_seconds": (
                sum(measured_durations)
                if unmeasured_command_count == 0
                else None
            ),
            "measured_external_command_seconds": sum(measured_durations),
            "measured_command_count": len(measured_durations),
            "unmeasured_command_count": unmeasured_command_count,
            "external_command_timing_complete": unmeasured_command_count == 0,
            "per_command_seconds": [
                {
                    "tool": item.get("tool", ""),
                    "duration_seconds": item.get("duration_seconds"),
                    "duration_status": item.get("duration_status"),
                }
                for item in command_records
            ],
            "workflow_wall_clock_seconds": workflow_wall_clock_seconds,
            "recorded_step_seconds_sum": sum(recorded_step_seconds),
            "step_timing_complete": step_timing_complete,
            "per_step": step_timing,
        },
        "output_index": indexed_outputs,
        "output_index_exclusions": [
            {"path": path, "reason": reason}
            for path, reason in sorted(output_index_exclusions.items())
        ],
        "report_notes": [
            "Technical completion is not equivalent to scientific validity.",
            "AUTO values not reported by external software are not guessed.",
            (
                "Species delimitation is not part of this phylogeny report; "
                "the separate COI exploration profile records ASAP candidate "
                "partitions as single-locus hypotheses."
            ),
            (
                "Mutable lifecycle metadata and self-referential report files "
                "are listed under output_index_exclusions instead of being "
                "assigned immediately stale hashes."
            ),
        ],
    }
    write_json_atomic(report_paths["summary_json"], reproducibility)

    summary_lines = [
        "# ARKHE reproducibility report",
        "",
        f"- Project: `{workflow.source.project_id}`",
        f"- Run: `{workflow.run_id}`",
        f"- Technical execution: **{technical_state}**",
        f"- Scientific QC: **{scientific_qc_state}**",
        f"- Result status: **{result_status}**",
        f"- MCMC convergence: **{actual['mcmc_state']}**",
        f"- Analysis reliability: **{analysis_reliability_state}**",
        *(f"- {reason}" for reason in reliability["reasons"]),
        "- Species delimitation: **NOT_RUN**",
        "",
        "## Requested, resolved, and actual parameters",
        "",
        *(
            f"- {row['section']}.{row['parameter']}: `{row['value']}`"
            for row in parameter_rows
        ),
        "",
        "## Accession, taxon, and gene mapping",
        "",
        *(
            (
                f"- `{item['accession_version'] or item['accession']}` → "
                f"`{item['taxon_id'] or item['display_name']}`; "
                f"requested={item['expected_gene'] or 'not recorded'}; "
                f"recognized={item['recognized_gene'] or 'not recorded'}; "
                f"status={item['final_status'] or 'not recorded'}"
            )
            for item in accession_rows
        ),
        *(
            ["- No accession-based input mapping was recorded for this project."]
            if not accession_rows
            else []
        ),
        "",
        "## Commands and durations",
        "",
        *(
            f"- `{item.get('command', '')}` — exit "
            f"{item.get('exit_code', '')}; "
            + (
                f"{item.get('duration_seconds')} s"
                if item.get("duration_seconds") is not None
                else "duration not measurable from legacy timestamp resolution"
            )
            for item in command_records
        ),
        "",
        "## Workflow step timing",
        "",
        f"- Wall-clock span: {workflow_wall_clock_seconds} s",
        f"- Complete per-step timing available: {step_timing_complete}",
        *(
            f"- `{item['step']}`: state={item['state']}; "
            f"duration={item['duration_seconds']} s; attempts={item['attempts']}"
            for item in step_timing
        ),
        "",
        "## Alignment and trimming statistics",
        "",
        *(
            f"- `{Path(str(item['path'])).name}`: "
            f"{item['sequence_count']} sequences; "
            f"length {item['minimum_length']}–{item['maximum_length']}; "
            f"missing/gap fraction={item['missing_or_gap_fraction']}"
            for item in alignment_statistics
        ),
        "",
        "## Concatenated matrix and partitions",
        "",
        *(
            [
                f"- Taxa: {actual['concatenated_matrix']['sequence_count']}",
                f"- Sites: {actual['concatenated_matrix']['alignment_length']}",
                "- Missing/gap fraction: "
                + str(actual["concatenated_matrix"]["missing_or_gap_fraction"]),
            ]
            if isinstance(actual.get("concatenated_matrix"), dict)
            else ["- Concatenated matrix was not found."]
        ),
        *(
            f"- Partition: `{definition}`"
            for definition in actual.get("partition_definitions", [])
        ),
        "",
        "## MrBayes convergence diagnostics",
        "",
        f"- State: **{actual['mcmc_state']}**",
        f"- ASDSF: {actual['asdsf']}",
        f"- Average PSRF: {actual['average_psrf']}",
        f"- Maximum PSRF: {actual['maximum_psrf']}",
        f"- Minimum ESS: {actual['minimum_ess']}",
        f"- Average ESS: {actual['average_ess']}",
        "",
        "## Warnings, failures, interruptions, and recovery",
        "",
        *(
            f"- {item['step']}: {item['state']} — {item['message']}"
            for item in issue_rows
        ),
        *([] if issue_rows else ["- None recorded by the workflow executor."]),
        "",
        "## Output index",
        "",
        *(
            f"- `{item['path']}` — {item['size']} bytes; SHA-256 "
            f"`{item['sha256']}`"
            for item in indexed_outputs
        ),
        "",
        "## Output-index exclusions",
        "",
        *(
            f"- `{path}` — {reason}"
            for path, reason in sorted(output_index_exclusions.items())
        ),
        "",
        "> Technical completion is not equivalent to scientific validity. "
        "Verify QC, convergence, alignments, models, and raw logs before publication.",
    ]
    report_paths["summary_md"].write_text(
        "\n".join(summary_lines) + "\n",
        encoding="utf-8",
    )
    status_items = reproducibility["status"]
    assert isinstance(status_items, dict)
    html_text = "\n".join(
        (
            "<!doctype html>",
            '<html lang="en"><head><meta charset="utf-8">',
            "<title>ARKHE reproducibility report</title>",
            "<style>body{font-family:system-ui,sans-serif;max-width:1100px;"
            "margin:2rem auto;padding:0 1rem;line-height:1.5}"
            "table{border-collapse:collapse;width:100%}th,td{border:1px solid #ccc;"
            "padding:.4rem;text-align:left;vertical-align:top}code{word-break:break-all}"
            ".warning{background:#fff4ce;padding:1rem}</style></head><body>",
            "<h1>ARKHE reproducibility report</h1>",
            "<h2>Status</h2><ul>",
            *(
                f"<li><strong>{html.escape(str(key))}</strong>: "
                f"{html.escape(str(value))}</li>"
                for key, value in status_items.items()
            ),
            "</ul><h2>Requested, resolved, and actual parameters</h2>"
            "<table><thead><tr>"
            "<th>Section</th><th>Parameter</th><th>Value</th></tr></thead><tbody>",
            *(
                "<tr><td>"
                + html.escape(str(row["section"]))
                + "</td><td>"
                + html.escape(str(row["parameter"]))
                + "</td><td><code>"
                + html.escape(str(row["value"]))
                + "</code></td></tr>"
                for row in parameter_rows
            ),
            "</tbody></table><h2>Accession, taxon, and gene mapping</h2>"
            "<table><thead><tr><th>Accession</th><th>Taxon</th>"
            "<th>Requested gene</th><th>Recognized gene</th>"
            "<th>Status</th></tr></thead><tbody>",
            *(
                "<tr><td><code>"
                + html.escape(
                    str(item["accession_version"] or item["accession"])
                )
                + "</code></td><td>"
                + html.escape(
                    str(item["taxon_id"] or item["display_name"])
                )
                + "</td><td>"
                + html.escape(str(item["expected_gene"]))
                + "</td><td>"
                + html.escape(str(item["recognized_gene"]))
                + "</td><td>"
                + html.escape(str(item["final_status"]))
                + "</td></tr>"
                for item in accession_rows
            ),
            "</tbody></table><h2>Commands</h2><ol>",
            *(
                "<li><code>"
                + html.escape(str(item.get("command", "")))
                + "</code> — exit "
                + html.escape(str(item.get("exit_code", "")))
                + "; "
                + (
                    html.escape(str(item.get("duration_seconds"))) + " s"
                    if item.get("duration_seconds") is not None
                    else "duration not measurable from legacy timestamp resolution"
                )
                + "</li>"
                for item in command_records
            ),
            "</ol><h2>Workflow step timing</h2><ul>",
            f"<li>Wall-clock span: {html.escape(str(workflow_wall_clock_seconds))} s</li>",
            f"<li>Complete per-step timing available: {html.escape(str(step_timing_complete))}</li>",
            *(
                "<li><code>"
                + html.escape(str(item["step"]))
                + "</code>: state="
                + html.escape(str(item["state"]))
                + "; duration="
                + html.escape(str(item["duration_seconds"]))
                + " s; attempts="
                + html.escape(str(item["attempts"]))
                + "</li>"
                for item in step_timing
            ),
            "</ul><h2>Output index</h2><table><thead><tr>"
            "<th>Path</th><th>Bytes</th><th>SHA-256</th></tr></thead><tbody>",
            *(
                "<tr><td><code>"
                + html.escape(str(item["path"]))
                + "</code></td><td>"
                + str(item["size"])
                + "</td><td><code>"
                + html.escape(str(item["sha256"]))
                + "</code></td></tr>"
                for item in indexed_outputs
            ),
            "</tbody></table><h2>Output-index exclusions</h2><ul>",
            *(
                "<li><code>"
                + html.escape(path)
                + "</code> — "
                + html.escape(reason)
                + "</li>"
                for path, reason in sorted(output_index_exclusions.items())
            ),
            "</ul>",
            '<p class="warning"><strong>Scientific-use warning:</strong> '
            "technical completion is not equivalent to scientific validity. "
            "Review QC, convergence, models, alignments, and raw logs.</p>",
            "</body></html>",
        )
    )
    report_paths["summary_html"].write_text(html_text + "\n", encoding="utf-8")
    return {
        "methods_en": methods_en,
        "methods_zh": methods_zh,
        "models": model_path,
        "parameters": parameter_path,
        "software_versions": versions_path,
        "commands": command_path,
        "input_provenance": provenance_path,
        "accession_map": accession_map_path,
        "convergence": convergence_path,
        "warnings": warnings,
        "summary_json": report_paths["summary_json"],
        "summary_md": report_paths["summary_md"],
        "summary_html": report_paths["summary_html"],
    }

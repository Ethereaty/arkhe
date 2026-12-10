"""Reproduce Arkhe's public four-marker ML integration check without global writes.

Every invocation creates a new attempt directory. No Bayesian inference is run.
The direct IQ-TREE comparison checks software integration, not biological truth.
Rerooting is additionally checked for preservation of support by bipartition.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time


BASE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def tree_splits(path):
    from Bio import Phylo

    tree = Phylo.read(path, "newick")
    names = [tip.name for tip in tree.get_terminals()]
    if len(names) != len(set(names)):
        raise RuntimeError("Duplicate names in inferred tree")
    all_names = set(names)
    splits = set()
    for clade in tree.find_clades():
        side = {tip.name for tip in clade.get_terminals()}
        other = all_names - side
        if len(side) >= 2 and len(other) >= 2:
            a, b = tuple(sorted(side)), tuple(sorted(other))
            splits.add(min(a, b, key=lambda value: (len(value), value)))
    return sorted(names), sorted(splits)


def likelihood(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Log-likelihood of the tree:\s*([-+\d.eE]+)", text)
    if not match:
        raise RuntimeError(f"No explicit log-likelihood found in {path}")
    return float(match.group(1))


def rooting_support_check(unrooted_path, rooted_path):
    """Compare supports by the represented unrooted edge, not a clade object."""
    from Bio import Phylo

    def inventory(path):
        tree = Phylo.read(path, "newick")
        names = [tip.name for tip in tree.get_terminals()]
        if len(names) != len(set(names)):
            raise RuntimeError("Duplicate names in rooting support check")
        all_names = set(names)
        split_supports = {}
        trivial_supports = []
        for clade in tree.find_clades():
            side = {tip.name for tip in clade.get_terminals()}
            other = all_names - side
            key = min(tuple(sorted(side)), tuple(sorted(other)), key=lambda value: (len(value), value))
            if len(side) >= 2 and len(other) >= 2:
                values = split_supports.setdefault(key, set())
                if clade.confidence is not None:
                    values.add(float(clade.confidence))
            elif clade.confidence is not None:
                trivial_supports.append((key, float(clade.confidence)))
        return sorted(names), {key: sorted(values) for key, values in split_supports.items()}, sorted(trivial_supports)

    raw_names, raw_splits, raw_trivial = inventory(unrooted_path)
    rooted_names, rooted_splits, rooted_trivial = inventory(rooted_path)
    records = [
        {"split_side": list(key), "unrooted_support": raw_splits.get(key), "rooted_support": rooted_splits.get(key)}
        for key in sorted(set(raw_splits) | set(rooted_splits))
    ]
    result = {
        "unrooted_tree": str(unrooted_path), "rooted_tree": str(rooted_path),
        "unrooted_tree_sha256": digest(unrooted_path), "rooted_tree_sha256": digest(rooted_path),
        "same_taxa": raw_names == rooted_names,
        "same_nontrivial_bipartitions": set(raw_splits) == set(rooted_splits),
        "same_support_by_bipartition": raw_splits == rooted_splits,
        "no_conflicting_support_on_one_bipartition": all(len(values) <= 1 for values in (*raw_splits.values(), *rooted_splits.values())),
        "no_added_trivial_or_root_support": rooted_trivial == raw_trivial,
        "unrooted_trivial_or_root_support": raw_trivial,
        "rooted_trivial_or_root_support": rooted_trivial,
        "supports": records,
        "interpretation": "Rerooting must retain each nontrivial unrooted edge support and must not transfer it to a singleton or whole-tree edge",
    }
    result["passed"] = all(result[key] for key in (
        "same_taxa", "same_nontrivial_bipartitions", "same_support_by_bipartition",
        "no_conflicting_support_on_one_bipartition", "no_added_trivial_or_root_support",
    ))
    return result


def compare_fresh_projects(reference, candidate):
    """Require two independently created projects to preserve numerical inputs."""
    expected_markers = {"COI", "16S", "18S", "28S"}
    reference_inputs = reference.get("materialized_input_hashes", {})
    candidate_inputs = candidate.get("materialized_input_hashes", {})
    reference_matrix, candidate_matrix = reference.get("matrix", {}), candidate.get("matrix", {})
    reference_ml, candidate_ml = reference.get("comparison", {}), candidate.get("comparison", {})
    # Earlier results are JSON lists; the current tree parser produces tuples.
    # Compare the represented bipartitions independently of that serialization.
    def split_keys(values):
        return sorted(tuple(sorted(side)) for side in (values or ()))

    a_lnl, b_lnl = reference_ml.get("pipeline_log_likelihood"), candidate_ml.get("pipeline_log_likelihood")
    difference = abs(a_lnl - b_lnl) if a_lnl is not None and b_lnl is not None else None
    checks = {
        "both_individual_validations_passed": all(item.get("status") == "PASS_TECHNICAL_INTEGRATION" for item in (reference, candidate)),
        "distinct_attempts": reference.get("attempt") != candidate.get("attempt"),
        "distinct_project_ids": reference.get("workflow_status", {}).get("project_id") != candidate.get("workflow_status", {}).get("project_id"),
        "same_public_input_hashes": reference.get("input_hashes") == candidate.get("input_hashes"),
        "same_data_manifest": reference.get("data_manifest_sha256") == candidate.get("data_manifest_sha256"),
        "same_core_source_hashes": reference.get("source_hashes") == candidate.get("source_hashes"),
        "source_stable_in_both_runs": all(item.get("source_unchanged_during_run") is True for item in (reference, candidate)),
        "same_tool_versions": reference.get("software_versions") == candidate.get("software_versions"),
        "same_parameters_and_genetic_code": reference.get("parameters") == candidate.get("parameters") and reference.get("genetic_code") == candidate.get("genetic_code"),
        "same_four_materialized_inputs": set(reference_inputs) == set(candidate_inputs) == expected_markers and reference_inputs == candidate_inputs,
        "materialized_inputs_stable_in_both_runs": all(item.get("materialized_inputs_unchanged") is True for item in (reference, candidate)),
        "same_matrix_sha256": bool(reference_matrix.get("sha256")) and reference_matrix.get("sha256") == candidate_matrix.get("sha256"),
        "same_partition_sha256": bool(reference_matrix.get("partition_sha256")) and reference_matrix.get("partition_sha256") == candidate_matrix.get("partition_sha256"),
        "same_unrooted_topology": bool(reference_ml.get("unrooted_splits")) and split_keys(reference_ml.get("unrooted_splits")) == split_keys(candidate_ml.get("unrooted_splits")),
        "same_log_likelihood": difference is not None and difference <= 1e-6,
        "rooting_support_preserved_in_both": all(item.get("rooting_support_validation", {}).get("passed") is True for item in (reference, candidate)),
    }
    return {
        "schema_version": 1, "reference_attempt": reference.get("attempt"), "candidate_attempt": candidate.get("attempt"),
        "checks": checks, "passed": all(checks.values()),
        "reference_materialized_input_hashes": reference_inputs, "candidate_materialized_input_hashes": candidate_inputs,
        "reference_matrix_sha256": reference_matrix.get("sha256"), "candidate_matrix_sha256": candidate_matrix.get("sha256"),
        "reference_tree_sha256": reference_ml.get("pipeline_tree_sha256"), "candidate_tree_sha256": candidate_ml.get("pipeline_tree_sha256"),
        "treefile_bytes_identical": reference_ml.get("pipeline_tree_sha256") == candidate_ml.get("pipeline_tree_sha256"),
        "reference_log_likelihood": a_lnl, "candidate_log_likelihood": b_lnl, "absolute_likelihood_difference": difference,
        "interpretation": "Technical repeatability across two fresh projects on the same software/hardware; this is not independent biological validation",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=BASE.parents[1])
    parser.add_argument("--data", type=Path, help="Default: SOURCE/examples/public_4gene/frozen_inputs")
    parser.add_argument("--output-root", type=Path, default=Path(tempfile.gettempdir()) / "arkhe_public_validation")
    parser.add_argument("--mafft", default=shutil.which("mafft") or "mafft")
    parser.add_argument("--clipkit", default=shutil.which("clipkit") or "clipkit")
    parser.add_argument("--iqtree", default=shutil.which("iqtree3") or shutil.which("iqtree2") or shutil.which("iqtree") or "iqtree3")
    parser.add_argument("--compare-attempt", type=Path, help="After this new run, compare against an earlier validation_summary.json")
    options = parser.parse_args()
    source = options.source.resolve()
    data = options.data.resolve() if options.data else source / "examples" / "public_4gene" / "frozen_inputs"
    output_root = options.output_root.resolve()
    try:
        output_root.relative_to(source)
    except ValueError:
        pass
    else:
        parser.error("--output-root must be outside the Arkhe source/install directory")
    output_root.mkdir(parents=True, exist_ok=True)
    attempt = Path(tempfile.mkdtemp(prefix="attempt-", dir=output_root))
    config_home = attempt / "isolated_config"
    config_home.mkdir()
    temp_home = attempt / "temporary"
    temp_home.mkdir()
    project = attempt / "project"
    analysis_id = "public-four-marker-ml"
    run_dir = project / "runs" / analysis_id
    tool_paths = {name: str(Path(getattr(options, name)).resolve()) for name in ("mafft", "clipkit", "iqtree")}
    environment = {
        **os.environ,
        "PYTHONPATH": str(source), "PYTHONDONTWRITEBYTECODE": "1",
        "ARKHE_CONFIG_HOME": str(config_home),
        "TREEWEAVER_CONFIG_HOME": str(config_home),
        "ARKHE_TOOL_HOME": str(attempt / "isolated_tools"),
        "TMPDIR": str(temp_home),
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
    }
    config = {
        "schema_version": 1, "tools": tool_paths, "language": "en",
        "mafft_command": tool_paths["mafft"], "trim_command": tool_paths["clipkit"],
        "iqtree_command": tool_paths["iqtree"],
        # This ML-only check never needs to launch MPI or a Bayesian inference tool.
        "mrbayes_command": str(attempt / "not-used-mrbayes"),
    }
    save_json(config_home / "config.json", config)
    parameters = {"iqtree": {"model": "GTR+G", "ufboot": 1000}, "random_seed": 24680}
    parameter_path = attempt / "parameters.json"
    save_json(parameter_path, parameters)
    summary = {
        "validation_schema_version": 2,
        "validation_contract": "Frozen inputs, actual parameters, primary artifact lineage, direct unrooted IQ-TREE agreement, and rerooted edge-support preservation",
        "purpose": "Real-tool integration validation with public accessions only",
        "scientific_validation": False, "taxonomic_conclusion": False,
        "started_at": timestamp(), "source": str(source), "attempt": str(attempt),
        "python": sys.version, "platform": platform.platform(),
        "runner_sha256": digest(__file__), "commands": [], "status": "RUNNING",
        "parameters": parameters, "genetic_code": 9,
        "rooting_policy": "Cestoplana_rubrocincta selected as biological outgroup and rooting reference before the DatasetSnapshot is frozen",
        "tool_paths": tool_paths,
    }
    summary_path = attempt / "validation_summary.json"

    def execute(label, command, cwd, timeout=900):
        stdout_path, stderr_path = attempt / f"{label}.stdout.log", attempt / f"{label}.stderr.log"
        record = {"label": label, "argv": command, "cwd": str(cwd), "started_at": timestamp()}
        summary["commands"].append(record)
        save_json(summary_path, summary)
        start = time.monotonic()
        with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
            result = subprocess.run(command, cwd=cwd, env=environment, stdin=subprocess.DEVNULL,
                                    stdout=stdout, stderr=stderr, timeout=timeout, check=False)
        record.update({"exit_code": result.returncode, "elapsed_seconds": round(time.monotonic() - start, 3),
                       "ended_at": timestamp(), "stdout": str(stdout_path), "stderr": str(stderr_path)})
        save_json(summary_path, summary)
        if result.returncode:
            raise RuntimeError(f"{label} returned {result.returncode}; inspect {stdout_path} and {stderr_path}")
        return result

    try:
        manifest = json.loads((data / "manifest.json").read_text(encoding="utf-8"))
        summary["data_manifest_sha256"] = digest(data / "manifest.json")
        summary["input_hashes"] = {}
        for marker in ("COI", "16S", "18S", "28S"):
            name = f"inputs/{marker}.fasta"
            actual = digest(data / name)
            if actual != manifest["files"][name]:
                raise RuntimeError(f"Public input checksum mismatch: {name}")
            summary["input_hashes"][marker] = actual
        for name, executable in tool_paths.items():
            if not Path(executable).is_file() or not os.access(executable, os.X_OK):
                raise RuntimeError(f"Missing executable: {executable}")
            execute(f"version-{name}", [executable, "--version"], attempt, timeout=30)
        summary["source_hashes"] = {
            str(path.relative_to(source)): digest(path)
            for path in sorted((source / "arkhe").glob("*.py"))
        }
        # Public project API sets biological roles before the public analysis CLI freezes them.
        os.environ.update({key: environment[key] for key in ("ARKHE_CONFIG_HOME", "TREEWEAVER_CONFIG_HOME", "ARKHE_TOOL_HOME", "TMPDIR")})
        sys.path.insert(0, str(source))
        from arkhe.project import ProjectGeneConfig, ProjectStore

        store = ProjectStore(project)
        store.create("Public four-marker integration validation", genes=tuple(
            ProjectGeneConfig(marker, f"input/raw/{marker}.fasta", "protein-coding" if marker == "COI" else "rDNA")
            for marker in ("COI", "16S", "18S", "28S")
        ))
        for marker in ("COI", "16S", "18S", "28S"):
            destination = project / "input" / "raw" / f"{marker}.fasta"
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(data / "inputs" / f"{marker}.fasta", destination)
        store.update(
            focal_taxa=("Amemiyaia_pacifica",),
            biological_outgroups=("Cestoplana_rubrocincta",),
            rooting_reference="Cestoplana_rubrocincta",
        )
        summary["project_preparation"] = {
            "interface": "ProjectStore.create/update + unchanged FASTA copies, followed by public analysis CLI",
            "biological_outgroups": ["Cestoplana_rubrocincta"],
            "focal_taxa": ["Amemiyaia_pacifica"],
            "focal_role_reason": "Public named-taxon demonstration reference only; not a candidate new species or delimitation claim",
            "rooting_reference": "Cestoplana_rubrocincta",
            "project_before_analysis_sha256": digest(project / "project.json"),
        }
        create = [sys.executable, "-m", "arkhe", "analysis", "new", "--type", "multilocus",
                  "--goal", "maximum_likelihood", "--project-root", str(project), "--bootstrap-repository",
                  "--analysis-id", analysis_id,
                  "--parameters", str(parameter_path), "--genetic-code", "9", "--resource-preset", "CUSTOM_1",
                  "--no-execute"]
        execute("analysis-create", create, attempt)
        snapshot = json.loads((run_dir / "dataset_snapshot.json").read_text(encoding="utf-8"))
        summary["dataset_snapshot"] = {
            "dataset_id": snapshot["dataset_id"], "dataset_hash": snapshot["dataset_hash"],
            "included_sequence_count": len(snapshot["included_sequence_ids"]),
            "excluded_sequence_count": len(snapshot["excluded_sequence_ids"]),
            "selection_rules": snapshot["selection_rules"], "file_sha256": digest(run_dir / "dataset_snapshot.json"),
        }
        summary["materialized_input_hashes"] = {
            marker: digest(run_dir / "inputs" / f"{marker}.fasta")
            for marker in ("COI", "16S", "18S", "28S")
        }
        execute("analysis-resume", [sys.executable, "-m", "arkhe", "analysis", "resume", analysis_id,
                                   "--project-root", str(project), "--non-interactive"], attempt)
        summary["materialized_inputs_unchanged"] = summary["materialized_input_hashes"] == {
            marker: digest(run_dir / "inputs" / f"{marker}.fasta") for marker in ("COI", "16S", "18S", "28S")
        }
        if not summary["materialized_inputs_unchanged"]:
            raise RuntimeError("Frozen materialized inputs changed during execution")
        workflow = json.loads((run_dir / "workflow.resolved.json").read_text(encoding="utf-8"))
        summary["resolved_parameters"] = workflow["resolved_parameters"]
        status = json.loads((run_dir / "workflow_execution_status.json").read_text(encoding="utf-8"))
        summary["workflow_status"] = status
        run_manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
        summary["actual_tool_commands"] = run_manifest["commands"]
        summary["software_versions"] = run_manifest["software_versions"]
        qc = json.loads((run_dir / "marker_qc" / "marker_qc_summary.json").read_text(encoding="utf-8"))
        summary["marker_qc"] = {
            "status": qc["status"], "automatic_exclusion": qc["automatic_exclusion"],
            "markers": [{"marker": item["marker"], "status": item["status"], "counts": item["counts"],
                         "record_lengths": {record["identifier"]: record["length"] for record in item["records"]},
                         "issues": [{"taxon": record["identifier"], **issue} for record in item["records"] for issue in record["issues"]]}
                        for item in qc["markers"]],
        }
        if status.get("overall_state") not in {"COMPLETED", "COMPLETED_WITH_WARNINGS"}:
            raise RuntimeError(f"Workflow did not complete: {status.get('overall_state')}")
        from arkhe.artifact_registry import ArtifactRegistry
        from arkhe.artifacts import ArtifactClass, ArtifactStatus

        registry = ArtifactRegistry.load(project, analysis_id)
        registry.refresh_file_statuses()
        primary = [item for item in registry.artifacts if item.run_id == analysis_id and item.artifact_class is ArtifactClass.PRIMARY]
        if not primary:
            raise RuntimeError("No current-run primary artifacts were registered")
        by_id = {item.artifact_id: item for item in registry.artifacts}

        def valid_lineage(item, visited=None):
            active = set(visited or ())
            if item.artifact_id in active or item.status is not ArtifactStatus.VALID:
                return False
            active.add(item.artifact_id)
            return all(source_id in by_id and valid_lineage(by_id[source_id], active) for source_id in item.source_artifact_ids)

        summary["primary_artifact_checks"] = [
            {"artifact_id": item.artifact_id, "artifact_type": item.artifact_type, "path": item.path,
             "status": item.status.value, "output_hash": item.output_hash, "valid_lineage": valid_lineage(item)}
            for item in primary
        ]
        if any(not item["valid_lineage"] for item in summary["primary_artifact_checks"]):
            raise RuntimeError("Current-run primary artifact status or lineage is invalid")
        inference = [item["argv"] for item in run_manifest["commands"] if "-B" in item["argv"] and "--seed" in item["argv"]]
        if len(inference) != 1:
            raise RuntimeError(f"Expected one seeded IQ-TREE inference command, found {len(inference)}")
        argv = inference[0]
        for flag, expected in (("-m", "GTR+G"), ("-B", "1000"), ("--seed", "24680"), ("-T", "1")):
            if argv[argv.index(flag) + 1] != expected:
                raise RuntimeError(f"Actual command disagrees with requested {flag}={expected}")
        matrix, partitions = Path(argv[argv.index("-s") + 1]), Path(argv[argv.index("-p") + 1])
        summary["direct_comparison_inputs"] = {str(path): digest(path) for path in (matrix, partitions)}
        from Bio import SeqIO

        matrix_records = list(SeqIO.parse(str(matrix), "fasta"))
        symbol_counts = Counter("".join(str(record.seq).upper() for record in matrix_records))
        acgt = sum(symbol_counts.get(base, 0) for base in "ACGT")
        total_cells = sum(symbol_counts.values())
        summary["matrix"] = {"taxon_count": len(matrix_records), "alignment_lengths": sorted({len(record.seq) for record in matrix_records}),
                             "partitions": partitions.read_text(encoding="utf-8"), "sha256": digest(matrix), "partition_sha256": digest(partitions),
                             "symbol_counts": dict(sorted(symbol_counts.items())), "total_cells": total_cells,
                             "acgt_cells": acgt, "non_acgt_cells": total_cells - acgt,
                             "non_acgt_fraction": (total_cells - acgt) / total_cells,
                             "missingness_note": "All four markers are represented for every taxon; gaps/ambiguities within the aligned markers remain and are counted explicitly"}
        summary["sequence_retention"] = {
            "source": "DatasetSnapshot included/excluded IDs plus per-marker QC record counts and automatic_exclusion flag",
            "included_sequences": len(snapshot["included_sequence_ids"]),
            "excluded_sequences": len(snapshot["excluded_sequence_ids"]),
            "qc_automatic_exclusion": qc["automatic_exclusion"],
            "qc_record_counts": {item["marker"]: item["counts"]["records"] for item in qc["markers"]},
            "interpretation": "No sequence was excluded; alignment/ClipKIT column filtering is a separate operation recorded in tool commands and site logs",
        }
        if len(snapshot["included_sequence_ids"]) != 20 or snapshot["excluded_sequence_ids"] or qc["automatic_exclusion"]:
            raise RuntimeError("Public demonstration did not retain all 20 input sequences")
        direct = attempt / "direct_iqtree"
        direct.mkdir()
        direct_prefix = direct / "same-inputs-model-seed"
        direct_argv = list(argv)
        direct_argv[direct_argv.index("--prefix") + 1] = str(direct_prefix)
        execute("direct-iqtree", direct_argv, direct)
        prefix_name = Path(argv[argv.index("--prefix") + 1]).name
        trees = list(run_dir.rglob(prefix_name + ".treefile"))
        reports = list(run_dir.rglob(prefix_name + ".iqtree"))
        if not trees or not reports:
            raise RuntimeError("Pipeline IQ-TREE outputs are missing")
        if len({digest(path) for path in trees}) != 1 or len({digest(path) for path in reports}) != 1:
            raise RuntimeError("Conflicting pipeline IQ-TREE output copies")
        observed_tree, direct_tree = trees[0], Path(str(direct_prefix) + ".treefile")
        observed_report, direct_report = reports[0], Path(str(direct_prefix) + ".iqtree")
        names, splits = tree_splits(observed_tree)
        direct_names, direct_splits = tree_splits(direct_tree)
        observed_lnl, direct_lnl = likelihood(observed_report), likelihood(direct_report)
        comparison = {
            "pipeline_tree": str(observed_tree), "direct_tree": str(direct_tree),
            "pipeline_tree_sha256": digest(observed_tree), "direct_tree_sha256": digest(direct_tree),
            "taxa": names, "taxon_count": len(names), "unrooted_splits": splits,
            "same_taxa": names == direct_names, "same_unrooted_topology": splits == direct_splits,
            "pipeline_log_likelihood": observed_lnl, "direct_log_likelihood": direct_lnl,
            "absolute_likelihood_difference": abs(observed_lnl - direct_lnl),
            "likelihood_tolerance": 1e-6,
            "interpretation": "Agreement verifies wrapper integration with identical software and inputs; it is not independent biological validation",
        }
        save_json(attempt / "iqtree_comparison.json", comparison)
        summary["comparison"] = comparison
        if not comparison["same_taxa"] or not comparison["same_unrooted_topology"] or comparison["absolute_likelihood_difference"] > 1e-6:
            raise RuntimeError("Direct IQ-TREE did not reproduce pipeline topology and likelihood")
        rooting = rooting_support_check(observed_tree, run_dir / "09_final_tree" / "ML_rooted.treefile")
        save_json(attempt / "rooting_support_comparison.json", rooting)
        summary["rooting_support_validation"] = rooting
        if not rooting["passed"]:
            raise RuntimeError("Rerooting changed nontrivial edge support or added a trivial/root support label")
        summary["status"] = "PASS_TECHNICAL_INTEGRATION"
    except Exception as error:
        summary["status"] = "FAILED"
        summary["error"] = f"{type(error).__name__}: {error}"
    finally:
        if "source_hashes" in summary:
            after = {str(path.relative_to(source)): digest(path) for path in sorted((source / "arkhe").glob("*.py"))}
            summary["source_hashes_after"] = after
            summary["source_unchanged_during_run"] = after == summary["source_hashes"]
            if after != summary["source_hashes"]:
                summary["status"] = "FAILED"
                summary["error"] = "Source modules changed during validation; repeat against a stable checkout"
        if options.compare_attempt:
            try:
                reference = json.loads(options.compare_attempt.read_text(encoding="utf-8"))
                fresh = compare_fresh_projects(reference, summary)
                summary["fresh_project_comparison"] = fresh
                save_json(output_root / "fresh_project_comparison.json", fresh)
                save_json(attempt / "fresh_project_comparison.json", fresh)
                if not fresh["passed"]:
                    summary["status"] = "FAILED"
                    summary.setdefault("error", "Fresh projects did not satisfy the repeatability checks")
            except Exception as error:
                summary["status"] = "FAILED"
                summary.setdefault("error", f"Fresh-project comparison failed: {error}")
        summary["ended_at"] = timestamp()
        if run_dir.exists():
            summary["run_dir"] = str(run_dir)
            summary["workflow_status_files"] = {
                str(path.relative_to(run_dir)): json.loads(path.read_text(encoding="utf-8"))
                for path in run_dir.rglob("workflow_execution_status.json")
            }
        save_json(summary_path, summary)
        save_json(output_root / "latest_run.json", {"attempt": str(attempt), "summary": str(summary_path), "status": summary["status"]})
        print(json.dumps({"status": summary["status"], "summary": str(summary_path), "error": summary.get("error")}, ensure_ascii=False), flush=True)
    return 0 if summary["status"] == "PASS_TECHNICAL_INTEGRATION" else 1


if __name__ == "__main__":
    raise SystemExit(main())

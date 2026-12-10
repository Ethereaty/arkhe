#!/usr/bin/env python3
"""Low-cost phase 5 acceptance against a copy of the phase 4.75 project."""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from arkhe.accession_input import assess_accessions, parse_accession_text
from arkhe.input_standardization import add_local_focal_sequences, standardize_local_fastas
from arkhe.ncbi_records import fetch_genbank_records, parse_genbank_text
from arkhe.parallel_runner import CommandTask, run_parallel_commands
from arkhe.prepared_data import (
    create_run_from_prepared_dataset,
    export_prepared_dataset,
    validate_prepared_dataset,
)
from arkhe.project import ProjectStore, now_iso, write_json_atomic
from arkhe.provenance_reports import generate_publication_reports
from arkhe.saturation import (
    DatasetDecision,
    SaturationMeasurement,
    make_saturation_record,
    write_saturation_outputs,
)
from arkhe.workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource, write_workflow_documents


def command_task(
    task_id: str,
    command: tuple[str, ...],
    cwd: Path,
    *,
    expected_outputs: tuple[Path, ...] = (),
    expected_globs: tuple[str, ...] = (),
    markers: tuple[str, ...],
    tool_logs: tuple[Path, ...] = (),
) -> CommandTask:
    return CommandTask(
        task_id,
        command,
        cwd,
        cwd / "stdout.log",
        cwd / "stderr.log",
        expected_outputs=expected_outputs,
        expected_globs=expected_globs,
        completion_markers=markers,
        completion_log_paths=tool_logs,
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("project_root", type=Path)
    parser.add_argument("--fixture", type=Path, required=True)
    arguments = parser.parse_args()
    store = ProjectStore(arguments.project_root)
    project = store.load()
    archived = store.project_root / "logs" / "clone_source_runs" / "VALIDATION_20260711_4gene"
    if not archived.is_dir():
        raise RuntimeError(f"Phase 4.75 source run not found in clone: {archived}")

    original_inputs = {gene.gene_name: store.project_root / "input" / f"{gene.gene_name}.fasta" for gene in project.genes}
    original_hashes = {name: __import__("hashlib").sha256(path.read_bytes()).hexdigest() for name, path in original_inputs.items()}
    standardized = standardize_local_fastas(
        store,
        original_inputs,
        focal_taxa=project.focal_taxa,
    )
    add_local_focal_sequences(
        store,
        {
            "COI": ">Validation_focal_2\nATGATGATG\n>Validation_focal_3\nATGATGATG\n",
        },
    )
    input_hashes_unchanged = all(
        __import__("hashlib").sha256(path.read_bytes()).hexdigest() == original_hashes[name]
        for name, path in original_inputs.items()
    )

    fixture_records = parse_genbank_text(arguments.fixture.read_text(encoding="utf-8"))
    fixture_requests = parse_accession_text("TEST0001 TEST0002 TEST0003")
    fixture_candidates = assess_accessions(fixture_requests, fixture_records)
    live = fetch_genbank_records(
        ("NC_012920.1",),
        email="treeweaver.validation@example.org",
        tool="TreeWeaverPhase5Validation",
    )

    rooting = store.project_root / "prepared_data" / "rooting_metadata.json"
    write_json_atomic(
        rooting,
        {
            "schema_version": 1,
            "biological_outgroups": list(project.biological_outgroups),
            "rooting_reference": list(project.rooting_reference_taxa),
        },
    )
    source_concat = archived / "06_concat"
    package_manifest = export_prepared_dataset(
        store,
        store.project_root / "prepared_data" / "phase4_75_verified_COI12",
        {
            "concatenated_matrix": source_concat / "combined_multigene.fasta",
            "partition_file": source_concat / "combined_multigene_partitions.txt",
            "taxa": store.taxon_metadata_path(),
            "rooting_metadata": rooting,
            "gene_coverage": source_concat / "gene_coverage.tsv",
            "missingness": source_concat / "taxon_missingness.tsv",
        },
        source_run_id="VALIDATION_20260711_4gene",
        dataset_label="COI12",
    )
    package = validate_prepared_dataset(package_manifest)
    matrix = package_manifest.parent / package["files"]["concatenated_matrix"]["path"]
    partition = package_manifest.parent / package["files"]["partition_file"]["path"]

    iqtree = store.project_root / "tools" / "bin" / "iqtree3"
    mb = store.project_root / "tools" / "bin" / "mb"
    source_nexus = archived / "08_mrbayes" / "VALIDATION_FINAL_MRBAYES.nex"
    if not source_nexus.is_file():
        source_nexus = archived / "08_mrbayes" / "combined_multigene_for_BI.nex"

    runs: dict[str, dict[str, object]] = {}
    ml_run = create_run_from_prepared_dataset(store, package_manifest, result_label="TEST")
    ml_dir = ml_run.run_dir / "iqtree"
    ml_prefix = ml_dir / "PHASE5_ML_ONLY"
    ml_task = command_task(
        "iqtree",
        (
            str(iqtree), "-s", str(matrix), "-st", "DNA", "-p", str(partition), "-m", "MFP+MERGE",
            "-B", "1000", "-T", "1", "--seed", "501", "--prefix", str(ml_prefix),
        ),
        ml_dir,
        expected_outputs=tuple(Path(str(ml_prefix) + suffix) for suffix in (".treefile", ".iqtree", ".log")),
        markers=("Analysis results written to", "Total wall-clock time used"),
        tool_logs=(Path(str(ml_prefix) + ".log"),),
    )
    ml_result = run_parallel_commands((ml_task,))["iqtree"]
    runs["ml_only"] = {"run_id": ml_run.run_id, "success": ml_result.succeeded, "returncode": ml_result.returncode}

    bi_run = create_run_from_prepared_dataset(store, package_manifest, result_label="TEST")
    bi_dir = bi_run.run_dir / "mrbayes"
    bi_dir.mkdir(parents=True)
    bi_nexus = bi_dir / source_nexus.name
    shutil.copy2(source_nexus, bi_nexus)
    bi_task = command_task(
        "mrbayes",
        (str(mb), bi_nexus.name),
        bi_dir,
        expected_globs=("*.con.tre", "*.mcmc", "*.run1.p", "*.run2.p", "*.run1.t", "*.run2.t"),
        markers=("Analysis completed",),
        tool_logs=(bi_dir / "log.txt", bi_dir / "BI log.txt"),
    )
    bi_result = run_parallel_commands((bi_task,))["mrbayes"]
    runs["bi_only"] = {"run_id": bi_run.run_id, "success": bi_result.succeeded, "returncode": bi_result.returncode}

    parallel_run = create_run_from_prepared_dataset(store, package_manifest, result_label="TEST")
    parallel_ml_dir = parallel_run.run_dir / "iqtree"
    parallel_mb_dir = parallel_run.run_dir / "mrbayes"
    parallel_mb_dir.mkdir(parents=True)
    parallel_nexus = parallel_mb_dir / source_nexus.name
    shutil.copy2(source_nexus, parallel_nexus)
    parallel_prefix = parallel_ml_dir / "PHASE5_PARALLEL_ML"
    parallel_tasks = (
        command_task(
            "iqtree",
            (
                str(iqtree), "-s", str(matrix), "-st", "DNA", "-p", str(partition), "-m", "MFP+MERGE",
                "-B", "1000", "-T", "1", "--seed", "502", "--prefix", str(parallel_prefix),
            ),
            parallel_ml_dir,
            expected_outputs=tuple(Path(str(parallel_prefix) + suffix) for suffix in (".treefile", ".iqtree", ".log")),
            markers=("Analysis results written to", "Total wall-clock time used"),
            tool_logs=(Path(str(parallel_prefix) + ".log"),),
        ),
        command_task(
            "mrbayes",
            (str(mb), parallel_nexus.name),
            parallel_mb_dir,
            expected_globs=("*.con.tre", "*.mcmc", "*.run1.p", "*.run2.p", "*.run1.t", "*.run2.t"),
            markers=("Analysis completed",),
            tool_logs=(parallel_mb_dir / "log.txt", parallel_mb_dir / "BI log.txt"),
        ),
    )
    parallel_results = run_parallel_commands(parallel_tasks)
    runs["parallel"] = {
        "run_id": parallel_run.run_id,
        "iqtree_success": parallel_results["iqtree"].succeeded,
        "mrbayes_success": parallel_results["mrbayes"].succeeded,
        "independent_logs": str(parallel_results["iqtree"].stdout_path) != str(parallel_results["mrbayes"].stdout_path),
    }

    exploratory = create_run_from_prepared_dataset(store, package_manifest, result_label="EXPLORATORY")
    formal = create_run_from_prepared_dataset(store, package_manifest, result_label="FORMAL_CANDIDATE")
    runs["reuse"] = {
        "exploratory_run": exploratory.run_id,
        "formal_run": formal.run_id,
        "separate_directories": exploratory.run_dir != formal.run_dir,
        "tree_results_reused": False,
    }

    saturation_record = make_saturation_record(
        (
            SaturationMeasurement("COI123", 10, 0.3, 0.7, 0.001, 0.6, 0.001),
            SaturationMeasurement("COI12", 10, 0.2, 0.7, 0.001, 0.6, 0.001),
            SaturationMeasurement("COI3", 10, 0.8, 0.7, 0.2, 0.6, 0.2),
        ),
        DatasetDecision.COI12,
        dambe_version="validation fixture",
        source_report="manual acceptance values",
    )
    saturation_paths = write_saturation_outputs(saturation_record, store.project_root / "reports" / "saturation_validation")

    report_source = WorkflowSource.create(
        project.project_id,
        AnalysisTarget.BOTH_PARALLEL,
        presets={"mafft": "AUTO", "iqtree": "TEST", "mrbayes": "TEST"},
        result_label="TEST",
        workflow_name="phase5_real_validation",
        coi_dataset="COI12",
    )
    report_workflow = ResolvedWorkflow(
        report_source,
        parallel_run.run_id,
        ("iqtree", "mrbayes"),
        (), (), (("iqtree", "mrbayes"),),
        {
            "mafft": {"preset_id": "AUTO"},
            "clipkit": {"COI": ["--codon", "--log"], "rDNA": ["--log"]},
            "iqtree": {"model": "MFP+MERGE", "sh_alrt": None, "ufboot": 1000, "bnni": False},
            "mrbayes": {"ngen": 2000, "nruns": 2, "nchains": 4, "samplefreq": 100, "diagnfreq": 1000, "burninfrac": 0.25},
            "resource": {"threads": 1},
            "random_seed": 502,
        },
        (),
    )
    write_workflow_documents(report_source, report_workflow, store.project_root, parallel_run.run_dir)
    manifest = {
        "software_versions": {"IQ-TREE": "3.1.3", "MrBayes": "3.2.7a"},
        "commands": [
            {"tool": key, "command": " ".join(result.command), "random_seed": None, "started_at": result.started_at, "ended_at": result.ended_at, "exit_code": result.returncode}
            for key, result in parallel_results.items()
        ],
        "input_files": {
            str(matrix): {"sha256": package["files"]["concatenated_matrix"]["sha256"], "size": matrix.stat().st_size},
            str(partition): {"sha256": package["files"]["partition_file"]["sha256"], "size": partition.stat().st_size},
        },
    }
    write_json_atomic(parallel_run.run_dir / "manifest.json", manifest)
    write_json_atomic(parallel_run.run_dir / "workflow_execution_status.json", {"overall_state": "COMPLETED"})
    report_outputs = generate_publication_reports(store, parallel_run.run_dir, report_workflow)

    validation = {
        "schema_version": 1,
        "validated_at": now_iso(),
        "project_id": store.load().project_id,
        "original_input_hashes_unchanged": input_hashes_unchanged,
        "standardized_genes": [item.gene for item in standardized.genes],
        "multiple_focal_taxa_added": ["Validation_focal_2", "Validation_focal_3"],
        "fixture_accession_candidates": len(fixture_candidates),
        "live_accession": {
            "attempted": True,
            "records": len(live.records),
            "failures": dict(live.failures),
        },
        "prepared_dataset_manifest": str(package_manifest),
        "runs": runs,
        "saturation_outputs": [str(path) for path in saturation_paths],
        "publication_reports": {name: str(path) for name, path in report_outputs.items()},
        "formal_long_runs": "dry-run only; 10M and 20M were not executed",
    }
    output = store.project_root / "reports" / "phase5_validation.json"
    write_json_atomic(output, validation)
    print(output)
    print(json.dumps(validation, ensure_ascii=False, indent=2))
    success = (
        input_hashes_unchanged
        and ml_result.succeeded
        and bi_result.succeeded
        and all(result.succeeded for result in parallel_results.values())
    )
    return 0 if success else 2


if __name__ == "__main__":
    raise SystemExit(main())

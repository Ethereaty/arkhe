"""Workflow handlers for the optional COI barcode-exploration profile."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable, Mapping

from .artifact_registry import (
    ArtifactRegistry,
    project_identifier,
    sha256_file,
    successful_artifact_parameters,
)
from .artifacts import Artifact, ArtifactClass, ArtifactStatus, TaxonScope
from .asap import AsapResult, run_asap
from .bptp import BptpResult, run_bptp
from .brand import ARKHE_VERSION
from .coi_tree import CoiTreeResult, run_coi_ml_tree
from .genetic_distance import (
    calculate_k2p,
    calculate_p_distance,
    write_k2p_outputs,
    write_p_distance_outputs,
)
from .marker_qc import (
    MarkerQCPolicy,
    MarkerQCResult,
    QCStatus,
    assess_marker,
    read_fasta,
    write_fasta,
    write_qc_outputs,
)
from .project import ProjectStore
from .workflow_schema import ResolvedWorkflow


def _registry(store: ProjectStore, run_dir: Path) -> ArtifactRegistry:
    return ArtifactRegistry.load(
        store.project_root,
        run_dir.name,
        run_dir / "artifact_registry.json",
        project_identifier(store.load()),
    )


def _selected_genes(store: ProjectStore, workflow: ResolvedWorkflow):
    selected = set(workflow.source.genes)
    return tuple(gene for gene in store.load().genes if gene.gene_name in selected)


def run_marker_qc_step(
    store: ProjectStore,
    run_dir: str | Path,
    workflow: ResolvedWorkflow,
) -> tuple[QCStatus, tuple[str, ...], tuple[Path, ...]]:
    run = Path(run_dir)
    parameters = dict(workflow.resolved_parameters)
    coi = dict(parameters.get("coi", {}))
    qc_values = dict(parameters.get("marker_qc", {}))
    registry = _registry(store, run)
    artifact_ids: list[str] = []
    output_paths: list[Path] = []
    results: list[MarkerQCResult] = []
    analysis_first_coi = (
        workflow.workflow_semantics_version == 2
        and workflow.source.analysis_target.value == "coi_barcode"
    )
    if analysis_first_coi:
        input_dir = (run / "inputs").resolve()
        materialization = _json_object(
            input_dir / "materialization_manifest.json"
        )
        marker_files = (
            materialization.get("marker_files", {})
            if isinstance(materialization, Mapping)
            else {}
        )
        coi_entries = [
            value
            for marker, value in marker_files.items()
            if str(marker).strip().upper() in {"COI", "COX1"}
            and isinstance(value, Mapping)
        ]
        if materialization is not None:
            if len(coi_entries) != 1:
                raise FileNotFoundError(
                    "COI barcode materialization must contain exactly one "
                    "COI/COX1 marker file"
                )
            source = (
                input_dir / str(coi_entries[0].get("path") or "")
            ).resolve()
        else:
            # Compatibility for early v2 fixtures created before the
            # materialization manifest became mandatory.
            candidates = tuple(
                path
                for path in (
                    input_dir / "COI.fasta",
                    input_dir / "COX1.fasta",
                )
                if path.is_file()
            )
            if len(candidates) != 1:
                raise FileNotFoundError(
                    "COI barcode inputs must contain exactly one COI/COX1 FASTA"
                )
            source = candidates[0].resolve()
        try:
            source.relative_to(input_dir)
        except ValueError as error:
            raise ValueError(
                "COI materialization path escapes analysis inputs"
            ) from error
        if not source.is_file() or source.stat().st_size == 0:
            raise FileNotFoundError(
                "COI barcode DatasetSnapshot materialization is missing: "
                f"{source}"
            )
        inputs = (("COI", True, source),)
    else:
        inputs = tuple(
            (
                gene.gene_name,
                gene.marker_type.casefold() == "protein-coding",
                (
                    run / "01_cleaned" / f"{gene.gene_name}_clean.fasta"
                    if (
                        run / "01_cleaned" / f"{gene.gene_name}_clean.fasta"
                    ).is_file()
                    else store.project_root / gene.input_file
                ),
            )
            for gene in _selected_genes(store, workflow)
        )
    for gene_name, protein_coding, source in inputs:
        policy = MarkerQCPolicy(
            marker_name=gene_name,
            protein_coding=protein_coding,
            genetic_code=coi.get("genetic_code") if protein_coding else None,
            preferred_frame=int(coi.get("reading_frame", 1)) if protein_coding else None,
            require_unique_frame=bool(qc_values.get("require_unique_frame", True)),
            min_length=(
                int(qc_values["min_length"])
                if qc_values.get("min_length") is not None
                else None
            ),
            max_length=(
                int(qc_values["max_length"])
                if qc_values.get("max_length") is not None
                else None
            ),
        )
        records = read_fasta(source)
        result = assess_marker(records, policy)
        results.append(result)
        destination = run / "marker_qc" / gene_name
        json_path, tsv_path = write_qc_outputs(result, destination)
        output_paths.extend((json_path, tsv_path))
        for path in (json_path, tsv_path):
            artifact = registry.register_file(
                path,
                "marker_qc_report",
                ArtifactClass.AUDIT,
                "marker_qc",
                gene=gene_name,
                taxon_scope=TaxonScope.ALL,
                input_hashes={str(source): sha256_file(source)},
                parameters=(
                    successful_artifact_parameters(
                        {"policy": result.to_dict()["policy"]}
                    )
                    if analysis_first_coi
                    else {"policy": result.to_dict()["policy"]}
                ),
                software_name="ARKHE",
                software_version=ARKHE_VERSION,
                status=ArtifactStatus.VALID,
                human_description=f"{gene_name} marker QC report",
                validation={"passed": result.status is not QCStatus.FAIL},
            )
            artifact_ids.append(artifact.artifact_id)
        if result.status is not QCStatus.FAIL:
            validated = write_fasta(
                records,
                destination / f"{gene_name}_validated.fasta",
            )
            output_paths.append(validated)
            artifact = registry.register_file(
                validated,
                "validated_marker_fasta",
                ArtifactClass.PRIMARY,
                "marker_qc",
                gene=gene_name,
                taxon_scope=TaxonScope.ALL,
                input_hashes={str(source): sha256_file(source)},
                parameters=(
                    successful_artifact_parameters(
                        {
                            "filtering": "none",
                            "qc_status": result.status.value,
                        }
                    )
                    if analysis_first_coi
                    else {
                        "filtering": "none",
                        "qc_status": result.status.value,
                    }
                ),
                software_name="ARKHE",
                software_version=ARKHE_VERSION,
                recommended_for_steps=(
                    ("coi_aware_alignment",)
                    if analysis_first_coi
                    else ("mafft", "k2p_distance")
                ),
                human_description=(
                    f"{gene_name} FASTA accepted without automatic sequence exclusion"
                ),
                validation={"passed": True, "qc_status": result.status.value},
            )
            artifact_ids.append(artifact.artifact_id)
    overall = (
        QCStatus.FAIL
        if any(result.status is QCStatus.FAIL for result in results)
        else QCStatus.WARN
        if any(result.status is QCStatus.WARN for result in results)
        else QCStatus.PASS
    )
    summary_path = run / "marker_qc" / "marker_qc_summary.json"
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "status": overall.value,
                "markers": [result.to_dict() for result in results],
                "automatic_exclusion": False,
            },
            ensure_ascii=False,
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    output_paths.append(summary_path)
    summary_artifact = registry.register_file(
        summary_path,
        "marker_qc_report",
        ArtifactClass.AUDIT,
        "marker_qc",
        parameters=(
            successful_artifact_parameters({"automatic_exclusion": False})
            if analysis_first_coi
            else {"automatic_exclusion": False}
        ),
        software_name="ARKHE",
        software_version=ARKHE_VERSION,
        human_description="Marker QC aggregate report",
        validation={"passed": overall is not QCStatus.FAIL},
    )
    artifact_ids.append(summary_artifact.artifact_id)
    registry.save()
    registry.write_indexes()
    return overall, tuple(artifact_ids), tuple(output_paths)


def find_coi_alignment(run_dir: str | Path) -> Path:
    run = Path(run_dir)
    candidates = [
        *sorted((run / "02_mafft").glob("COI*_codon_aligned.fasta")),
        *sorted((run / "02_mafft").glob("COX1*_codon_aligned.fasta")),
        *sorted((run / "02_mafft").glob("COI*_mafft.fasta")),
        *sorted((run / "02_mafft").glob("COX1*_mafft.fasta")),
    ]
    if not candidates:
        raise FileNotFoundError("No COI/COX1 alignment was produced by the MAFFT step")
    return candidates[0]


def _current_artifact(
    registry: ArtifactRegistry,
    artifact_id: str,
    run: Path,
    path: str | Path,
    allowed_types: Iterable[str],
) -> Artifact:
    """Require an explicit, valid artifact owned by this AnalysisInstance."""
    artifact = registry.get(str(artifact_id))
    if artifact.run_id != run.name:
        raise ValueError(
            f"Artifact {artifact.artifact_id} belongs to analysis {artifact.run_id}, "
            f"not {run.name}"
        )
    if artifact.status is not ArtifactStatus.VALID:
        raise ValueError(
            f"Artifact {artifact.artifact_id} is not valid: {artifact.status.value}"
        )
    if artifact.artifact_type not in set(allowed_types):
        raise ValueError(
            f"Artifact {artifact.artifact_id} has incompatible type "
            f"{artifact.artifact_type}"
        )
    resolved = registry.resolve_path(artifact).resolve()
    expected = Path(path).expanduser().resolve()
    if resolved != expected:
        raise ValueError(
            f"Artifact {artifact.artifact_id} path does not match the requested input"
        )
    if not resolved.is_file() or sha256_file(resolved) != artifact.output_hash:
        raise ValueError(
            f"Artifact {artifact.artifact_id} file hash no longer matches its registry"
        )
    return artifact


def run_p_distance_step(
    store: ProjectStore,
    run_dir: str | Path,
    *,
    alignment_path: str | Path | None = None,
    alignment_artifact_id: str = "",
) -> tuple[tuple[str, ...], tuple[Path, ...]]:
    """Run p-distance as a sibling of K2P and ASAP.

    ``alignment_path`` plus ``alignment_artifact_id`` is the analysis-first
    contract.  Omitting both retains the frozen v1 discovery behavior.
    """
    run = Path(run_dir)
    alignment = (
        Path(alignment_path).expanduser().resolve()
        if alignment_path is not None
        else find_coi_alignment(run)
    )
    registry = _registry(store, run)
    source_ids: tuple[str, ...] = ()
    if alignment_artifact_id:
        source = _current_artifact(
            registry,
            alignment_artifact_id,
            run,
            alignment,
            ("aligned_fasta", "codon_alignment"),
        )
        source_ids = (source.artifact_id,)
    elif alignment_path is not None:
        raise ValueError(
            "analysis-first p-distance requires alignment_artifact_id"
        )
    result = calculate_p_distance(read_fasta(alignment))
    paths = write_p_distance_outputs(
        result,
        run / "coi_exploration" / "p_distance",
    )
    artifact_ids: list[str] = []
    for path, artifact_type, artifact_class in (
        (paths[0], "p_distance_matrix", ArtifactClass.PRIMARY),
        (paths[1], "p_distance_pairs", ArtifactClass.DERIVED),
        (paths[2], "p_distance_summary", ArtifactClass.AUDIT),
    ):
        artifact = registry.register_file(
            path,
            artifact_type,
            artifact_class,
            "p_distance",
            gene="COI",
            taxon_scope=TaxonScope.ALL,
            source_artifact_ids=source_ids,
            input_hashes={str(alignment): sha256_file(alignment)},
            parameters=(
                successful_artifact_parameters(
                    {
                        "method": "uncorrected_p_distance",
                        "missing_policy": result.missing_policy,
                    }
                )
                if source_ids
                else {
                    "method": "uncorrected_p_distance",
                    "missing_policy": result.missing_policy,
                }
            ),
            software_name="ARKHE",
            software_version=ARKHE_VERSION,
            recommended_for_steps=("barcode_report",),
            human_description=f"COI {artifact_type}",
            validation={
                "passed": True,
                "undefined_pairs": sum(
                    pair.distance is None for pair in result.pairs
                ),
            },
        )
        artifact_ids.append(artifact.artifact_id)
    registry.save()
    registry.write_indexes()
    return tuple(artifact_ids), paths


def run_k2p_step(
    store: ProjectStore,
    run_dir: str | Path,
    *,
    alignment_path: str | Path | None = None,
    alignment_artifact_id: str = "",
) -> tuple[tuple[str, ...], tuple[Path, ...]]:
    run = Path(run_dir)
    alignment = (
        Path(alignment_path).expanduser().resolve()
        if alignment_path is not None
        else find_coi_alignment(run)
    )
    registry = _registry(store, run)
    source_ids: tuple[str, ...] = ()
    if alignment_artifact_id:
        source = _current_artifact(
            registry,
            alignment_artifact_id,
            run,
            alignment,
            ("aligned_fasta", "codon_alignment"),
        )
        source_ids = (source.artifact_id,)
    elif alignment_path is not None:
        raise ValueError("analysis-first K2P requires alignment_artifact_id")
    result = calculate_k2p(read_fasta(alignment))
    paths = write_k2p_outputs(result, run / "coi_exploration" / "k2p")
    artifact_ids: list[str] = []
    for path, artifact_type, artifact_class in (
        (paths[0], "distance_matrix", ArtifactClass.PRIMARY),
        (paths[1], "distance_pairs", ArtifactClass.DERIVED),
        (paths[2], "distance_summary", ArtifactClass.AUDIT),
    ):
        artifact = registry.register_file(
            path,
            artifact_type,
            artifact_class,
            "k2p_distance",
            gene="COI",
            taxon_scope=TaxonScope.ALL,
            source_artifact_ids=source_ids,
            input_hashes={str(alignment): sha256_file(alignment)},
            parameters=(
                successful_artifact_parameters(
                    {
                        "method": "K2P",
                        "missing_policy": result.missing_policy,
                    }
                )
                if source_ids
                else {
                    "method": "K2P",
                    "missing_policy": result.missing_policy,
                }
            ),
            software_name="ARKHE",
            software_version=ARKHE_VERSION,
            recommended_for_steps=(
                ("barcode_report",)
                if source_ids
                else ("asap", "barcode_report")
            ),
            human_description=f"COI {artifact_type}",
            validation={
                "passed": True,
                "undefined_pairs": sum(pair.distance is None for pair in result.pairs),
            },
        )
        artifact_ids.append(artifact.artifact_id)
    registry.save()
    registry.write_indexes()
    return tuple(artifact_ids), paths


def run_asap_step(
    store: ProjectStore,
    run_dir: str | Path,
    workflow: ResolvedWorkflow,
    *,
    alignment_path: str | Path | None = None,
    alignment_artifact_id: str = "",
) -> tuple[AsapResult, tuple[str, ...], tuple[Path, ...]]:
    run = Path(run_dir)
    alignment = (
        Path(alignment_path).expanduser().resolve()
        if alignment_path is not None
        else find_coi_alignment(run)
    )
    registry = _registry(store, run)
    source_ids: tuple[str, ...] = ()
    if alignment_artifact_id:
        source = _current_artifact(
            registry,
            alignment_artifact_id,
            run,
            alignment,
            ("aligned_fasta", "codon_alignment"),
        )
        source_ids = (source.artifact_id,)
    elif alignment_path is not None:
        raise ValueError("analysis-first ASAP requires alignment_artifact_id")
    settings = dict(workflow.resolved_parameters.get("asap", {}))
    result, manifest = run_asap(
        alignment,
        run / "coi_exploration" / "asap",
        executable=str(settings.get("executable") or ""),
        distance_model=str(settings.get("distance_model") or "K2P"),
    )
    if alignment_artifact_id:
        _current_artifact(registry, alignment_artifact_id, run, alignment,
                          ("aligned_fasta", "codon_alignment"))
    artifact_ids: list[str] = []
    status = (
        ArtifactStatus.VALID
        if result.state == "COMPLETED"
        else ArtifactStatus.FAILED
    )
    analysis_first = workflow.workflow_semantics_version == 2
    manifest_parameters = {
        "distance_model": result.distance_model,
        "command": list(result.command),
    }
    manifest_artifact = registry.register_file(
        manifest,
        "asap_result",
        ArtifactClass.AUDIT,
        "asap",
        gene="COI",
        source_artifact_ids=source_ids,
        input_hashes={str(alignment): sha256_file(alignment)},
        parameters=(
            successful_artifact_parameters(manifest_parameters)
            if analysis_first and status is ArtifactStatus.VALID
            else manifest_parameters
        ),
        software_name="ASAP",
        software_version=result.executable_version,
        status=status,
        stale_reason="" if status is ArtifactStatus.VALID else result.message,
        human_description="Local ASAP execution record",
        validation={"passed": status is ArtifactStatus.VALID, "state": result.state},
    )
    artifact_ids.append(manifest_artifact.artifact_id)
    output_paths = [manifest]
    if result.state == "COMPLETED":
        for value in result.output_files:
            path = Path(value)
            if not path.is_file() or path in {Path(result.stdout_path), Path(result.stderr_path)}:
                continue
            output_paths.append(path)
            artifact = registry.register_file(
                path,
                "delimitation_result",
                ArtifactClass.DERIVED,
                "asap",
                gene="COI",
                taxon_scope=TaxonScope.ALL,
                source_artifact_ids=(manifest_artifact.artifact_id,),
                parameters=(
                    successful_artifact_parameters(
                        {
                            "interpretation": (
                                "exploratory_single_locus_hypothesis"
                            ),
                            "distance_model": result.distance_model,
                        }
                    )
                    if analysis_first
                    else {
                        "interpretation": (
                            "exploratory_single_locus_hypothesis"
                        ),
                        "distance_model": result.distance_model,
                    }
                ),
                software_name="ASAP",
                software_version=result.executable_version,
                recommended_for_steps=("barcode_report",),
                human_description="Exploratory ASAP candidate-partition output",
                validation={"passed": True, "taxonomic_conclusion": False},
            )
            artifact_ids.append(artifact.artifact_id)
    registry.save()
    registry.write_indexes()
    return result, tuple(artifact_ids), tuple(output_paths)


def run_coi_tree_step(
    store: ProjectStore,
    run_dir: str | Path,
    *,
    alignment_path: str | Path,
    alignment_artifact_id: str,
    analysis_id: str,
    dataset_id: str,
    expected_sequence_ids: Iterable[str],
    settings: Mapping[str, Any] | None = None,
) -> tuple[CoiTreeResult, tuple[str, ...], tuple[Path, ...]]:
    """Build the current AnalysisInstance's strict COI ML tree."""
    run = Path(run_dir)
    if str(analysis_id) != run.name:
        raise ValueError("analysis_id must equal the runs/<run_id> directory name")
    alignment = Path(alignment_path).expanduser().resolve()
    registry = _registry(store, run)
    source = _current_artifact(
        registry,
        alignment_artifact_id,
        run,
        alignment,
        ("aligned_fasta", "codon_alignment"),
    )
    values = dict(settings or {})
    result, manifest = run_coi_ml_tree(
        alignment,
        run / "coi_exploration" / "coi_tree",
        analysis_id=analysis_id,
        dataset_id=dataset_id,
        alignment_artifact_id=source.artifact_id,
        expected_sequence_ids=expected_sequence_ids,
        executable=str(values.get("executable") or ""),
        model=str(values.get("model") or "MFP"),
        seed=int(values.get("seed", 12345)),
        threads=values.get("threads", "AUTO"),
        ufboot=int(values.get("ufboot", 1000)),
    )
    status = (
        ArtifactStatus.VALID
        if result.state == "COMPLETED"
        else ArtifactStatus.FAILED
    )
    _current_artifact(registry, alignment_artifact_id, run, alignment,
                      ("aligned_fasta", "codon_alignment"))
    manifest_parameters = {
        "analysis_id": analysis_id,
        "dataset_id": dataset_id,
        "model": result.model,
        "seed": result.seed,
        "reported_seed": result.reported_seed,
        "threads": result.threads,
        "ufboot": result.ufboot,
        "command": list(result.command),
    }
    manifest_artifact = registry.register_file(
        manifest,
        "coi_tree_manifest",
        ArtifactClass.AUDIT,
        "coi_ml_tree",
        gene="COI",
        taxon_scope=TaxonScope.ALL,
        source_artifact_ids=(source.artifact_id,),
        input_hashes={str(alignment): sha256_file(alignment)},
        parameters=(
            successful_artifact_parameters(manifest_parameters)
            if status is ArtifactStatus.VALID
            else manifest_parameters
        ),
        software_name="IQ-TREE",
        software_version=result.executable_version,
        status=status,
        stale_reason="" if status is ArtifactStatus.VALID else result.message,
        recommended_for_steps=("bptp", "barcode_report"),
        human_description="COI ML tree execution and lineage manifest",
        validation={
            "passed": status is ArtifactStatus.VALID,
            "state": result.state,
            "dataset_id": dataset_id,
            "tip_ids": list(result.tip_ids),
            "branch_length_unit": result.branch_length_unit,
        },
    )
    artifact_ids = [manifest_artifact.artifact_id]
    output_paths = [manifest]
    for path_value, artifact_type in (
        (result.stdout_path, "stdout"),
        (result.stderr_path, "stderr"),
    ):
        path = Path(path_value)
        if not path.is_file():
            continue
        output_paths.append(path)
        log_artifact = registry.register_file(
            path,
            artifact_type,
            ArtifactClass.AUDIT,
            "coi_ml_tree",
            gene="COI",
            source_artifact_ids=(source.artifact_id,),
            parameters=(
                successful_artifact_parameters({"state": result.state})
                if status is ArtifactStatus.VALID
                else {"state": result.state}
            ),
            software_name="IQ-TREE",
            software_version=result.executable_version,
            status=status,
            stale_reason="" if status is ArtifactStatus.VALID else result.message,
            human_description=f"COI IQ-TREE {artifact_type}",
            validation={"state": result.state},
        )
        artifact_ids.append(log_artifact.artifact_id)
    if result.state == "COMPLETED":
        tree = Path(result.tree_path)
        output_paths.append(tree)
        tree_artifact = registry.register_file(
            tree,
            "coi_ml_tree",
            ArtifactClass.PRIMARY,
            "coi_ml_tree",
            gene="COI",
            taxon_scope=TaxonScope.ALL,
            source_artifact_ids=(
                source.artifact_id,
                manifest_artifact.artifact_id,
            ),
            input_hashes={str(alignment): sha256_file(alignment)},
            parameters=successful_artifact_parameters(
                {
                    "analysis_id": analysis_id,
                    "dataset_id": dataset_id,
                    "model": result.model,
                    "ufboot": result.ufboot,
                    "branch_length_unit": result.branch_length_unit,
                }
            ),
            software_name="IQ-TREE",
            software_version=result.executable_version,
            recommended_for_steps=("bptp", "barcode_report"),
            human_description="Current-analysis COI maximum-likelihood tree",
            validation={
                "passed": True,
                "tip_ids": list(result.tip_ids),
                "tree_sha256": result.tree_sha256,
                "branch_lengths_present": True,
            },
        )
        artifact_ids.append(tree_artifact.artifact_id)
        for output in result.output_files:
            path = Path(output)
            if path.is_file() and path not in output_paths:
                output_paths.append(path)
    registry.save()
    registry.write_indexes()
    return result, tuple(artifact_ids), tuple(output_paths)


def run_bptp_step(
    store: ProjectStore,
    run_dir: str | Path,
    *,
    tree_path: str | Path,
    tree_artifact_id: str,
    tree_manifest_path: str | Path,
    tree_manifest_artifact_id: str,
    analysis_id: str,
    dataset_id: str,
    expected_sequence_ids: Iterable[str],
    settings: Mapping[str, Any] | None = None,
) -> tuple[BptpResult, tuple[str, ...], tuple[Path, ...]]:
    """Run bPTP only from the current AnalysisInstance's registered COI tree."""
    run = Path(run_dir)
    if str(analysis_id) != run.name:
        raise ValueError("analysis_id must equal the runs/<run_id> directory name")
    tree = Path(tree_path).expanduser().resolve()
    tree_manifest = Path(tree_manifest_path).expanduser().resolve()
    registry = _registry(store, run)
    tree_source = _current_artifact(
        registry,
        tree_artifact_id,
        run,
        tree,
        ("coi_ml_tree",),
    )
    manifest_source = _current_artifact(
        registry,
        tree_manifest_artifact_id,
        run,
        tree_manifest,
        ("coi_tree_manifest",),
    )
    values = dict(settings or {})
    result, manifest = run_bptp(
        tree,
        tree_manifest,
        run / "coi_exploration" / "bptp",
        analysis_id=analysis_id,
        dataset_id=dataset_id,
        tree_artifact_id=tree_source.artifact_id,
        expected_sequence_ids=expected_sequence_ids,
        executable=str(values.get("executable") or ""),
        mcmc_generations=int(values.get("mcmc_generations", 10000)),
        thinning=int(values.get("thinning", 100)),
        burnin=float(values.get("burnin", 0.1)),
        seed=int(values.get("seed", 1234)),
        starting_method=str(values.get("starting_method") or "H1"),
        reroot_longest_branch=bool(values.get("reroot_longest_branch", False)),
        outgroup_sequence_ids=tuple(values.get("outgroup_sequence_ids", ())),
        remove_outgroups=bool(values.get("remove_outgroups", False)),
        source_revision=str(values.get("source_revision") or ""),
    )
    status = (
        ArtifactStatus.VALID
        if result.state == "COMPLETED"
        else ArtifactStatus.FAILED
    )
    _current_artifact(registry, tree_artifact_id, run, tree, ("coi_ml_tree",))
    _current_artifact(registry, tree_manifest_artifact_id, run, tree_manifest, ("coi_tree_manifest",))
    source_ids = (tree_source.artifact_id, manifest_source.artifact_id)
    result_parameters = {
        "analysis_id": analysis_id,
        "dataset_id": dataset_id,
        "mcmc_generations": result.mcmc_generations,
        "thinning": result.thinning,
        "burnin": result.burnin,
        "seed": result.seed,
        "starting_method": result.starting_method,
        "command": list(result.command),
        "interpretation": "exploratory_single_locus_hypothesis",
    }
    result_artifact = registry.register_file(
        manifest,
        "bptp_result",
        ArtifactClass.AUDIT,
        "bptp",
        gene="COI",
        taxon_scope=TaxonScope.ALL,
        source_artifact_ids=source_ids,
        input_hashes={str(tree): sha256_file(tree)},
        parameters=(
            successful_artifact_parameters(result_parameters)
            if status is ArtifactStatus.VALID
            else result_parameters
        ),
        software_name="bPTP",
        software_version=result.executable_version,
        status=status,
        stale_reason="" if status is ArtifactStatus.VALID else result.message,
        recommended_for_steps=("barcode_report",),
        human_description="Local bPTP execution and provenance manifest",
        validation={
            "passed": status is ArtifactStatus.VALID,
            "state": result.state,
            "convergence_status": result.convergence_status,
            "taxonomic_conclusion": False,
        },
    )
    artifact_ids = [result_artifact.artifact_id]
    output_paths = [manifest]
    for path_value, artifact_type in (
        (result.stdout_path, "stdout"),
        (result.stderr_path, "stderr"),
    ):
        path = Path(path_value)
        if not path.is_file():
            continue
        output_paths.append(path)
        artifact = registry.register_file(
            path,
            artifact_type,
            ArtifactClass.AUDIT,
            "bptp",
            gene="COI",
            source_artifact_ids=source_ids,
            parameters=(
                successful_artifact_parameters({"state": result.state})
                if status is ArtifactStatus.VALID
                else {"state": result.state}
            ),
            software_name="bPTP",
            software_version=result.executable_version,
            status=status,
            stale_reason="" if status is ArtifactStatus.VALID else result.message,
            human_description=f"bPTP {artifact_type}",
            validation={"state": result.state},
        )
        artifact_ids.append(artifact.artifact_id)
    if result.state == "COMPLETED":
        for path_value in result.raw_output_files:
            path = Path(path_value)
            if not path.is_file():
                continue
            output_paths.append(path)
            artifact = registry.register_file(
                path,
                "delimitation_result",
                ArtifactClass.DERIVED,
                "bptp",
                gene="COI",
                taxon_scope=TaxonScope.ALL,
                source_artifact_ids=(
                    *source_ids,
                    result_artifact.artifact_id,
                ),
                parameters=successful_artifact_parameters(
                    {
                        "interpretation": (
                            "exploratory_single_locus_hypothesis"
                        ),
                        "raw_official_output": True,
                    }
                ),
                software_name="bPTP",
                software_version=result.executable_version,
                recommended_for_steps=("barcode_report",),
                human_description=f"Raw bPTP output {path.name}",
                validation={
                    "passed": True,
                    "convergence_status": result.convergence_status,
                    "taxonomic_conclusion": False,
                },
            )
            artifact_ids.append(artifact.artifact_id)
        for path_value in (result.partition_json_path, result.partition_tsv_path):
            path = Path(path_value)
            if not path.is_file():
                continue
            output_paths.append(path)
            artifact = registry.register_file(
                path,
                "species_partition",
                ArtifactClass.PRIMARY,
                "bptp",
                gene="COI",
                taxon_scope=TaxonScope.ALL,
                source_artifact_ids=(
                    *source_ids,
                    result_artifact.artifact_id,
                ),
                parameters=successful_artifact_parameters(
                    {
                        "interpretation": (
                            "exploratory_single_locus_hypothesis"
                        ),
                        "species_count": result.species_count,
                    }
                ),
                software_name="bPTP",
                software_version=result.executable_version,
                recommended_for_steps=("barcode_report",),
                human_description="Normalized exploratory bPTP species partition",
                validation={
                    "passed": True,
                    "convergence_status": result.convergence_status,
                    "taxonomic_conclusion": False,
                },
            )
            artifact_ids.append(artifact.artifact_id)
    registry.save()
    registry.write_indexes()
    return result, tuple(artifact_ids), tuple(output_paths)


_REPORT_NODES: dict[str, tuple[str, ...]] = {
    "marker_qc": ("marker_qc",),
    "coi_aware_alignment": (
        "coi_aware_alignment",
        "coi_alignment",
        "mafft",
    ),
    "p_distance": ("p_distance",),
    "k2p_distance": ("k2p_distance",),
    "asap": ("asap",),
    "coi_ml_tree": ("coi_ml_tree", "coi_tree"),
    "bptp": ("bptp",),
}


def _json_object(path: Path) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def _snapshot_document(
    run: Path,
    supplied: Mapping[str, Any] | object | None,
) -> dict[str, Any]:
    if supplied is None:
        return _json_object(run / "dataset_snapshot.json") or {}
    if isinstance(supplied, Mapping):
        return dict(supplied)
    to_dict = getattr(supplied, "to_dict", None)
    if callable(to_dict):
        value = to_dict()
        return dict(value) if isinstance(value, Mapping) else {}
    raise TypeError("dataset_snapshot must be a mapping or provide to_dict()")


def _report_state(raw: str) -> str:
    state = str(raw).strip().upper()
    if state in {"COMPLETED", "COMPLETED_WITH_WARNINGS"}:
        return "COMPLETED"
    if state == "BLOCKED_TOOL_MISSING":
        return "BLOCKED_TOOL_MISSING"
    return "FAILED"


def _node_states(
    run: Path,
    registry: ArtifactRegistry,
    selected_nodes: Iterable[str] | None,
) -> tuple[dict[str, str], dict[str, dict[str, Any]]]:
    workflow_status = _json_object(run / "workflow_execution_status.json") or {}
    raw_steps = workflow_status.get("steps", {})
    step_records = raw_steps if isinstance(raw_steps, dict) else {}
    selected = (
        {str(value) for value in selected_nodes}
        if selected_nodes is not None
        else set(step_records)
    )
    if not selected:
        selected.update(
            artifact.producer_step
            for artifact in registry.artifacts
            if artifact.producer_step != "barcode_report"
        )
    details: dict[str, dict[str, Any]] = {}
    states: dict[str, str] = {}
    manifests = {
        "asap": run / "coi_exploration" / "asap" / "asap_result.json",
        "coi_ml_tree": (
            run / "coi_exploration" / "coi_tree" / "coi_tree_result.json"
        ),
        "bptp": run / "coi_exploration" / "bptp" / "bptp_result.json",
    }
    for node, aliases in _REPORT_NODES.items():
        matching = [alias for alias in aliases if alias in selected]
        if not matching:
            states[node] = "NOT_SELECTED"
            details[node] = {"selected": False}
            continue
        state = ""
        detail: dict[str, Any] = {"selected": True}
        for alias in matching:
            raw = step_records.get(alias)
            if isinstance(raw, dict) and raw.get("state"):
                state = _report_state(str(raw.get("state")))
                detail.update(
                    {
                        "workflow_state": str(raw.get("state")),
                        "message": str(raw.get("message") or ""),
                        "reason_code": str(raw.get("reason_code") or ""),
                    }
                )
                break
        manifest = None
        if node in manifests:
            legacy = manifests[node]
            # Bind to the executor's selected attempt, never a previous successful sibling.
            ids = raw.get("artifact_ids", ()) if isinstance(raw, dict) else ()
            candidates = [a for a in registry.artifacts if a.producer_step in aliases
                          and (not ids or a.artifact_id in ids)
                          and registry.resolve_path(a).name == legacy.name]
            if candidates and (not state or state == "COMPLETED" or ids):
                item = max(candidates, key=lambda a: (a.created_at, a.artifact_id))
                path = registry.resolve_path(item)
                if path.is_file() and sha256_file(path) == item.output_hash:
                    manifest = _json_object(path)
            elif not state and not any(legacy.parent.glob("attempt-*")):
                manifest = _json_object(legacy)
        if manifest is not None and manifest.get("state"):
            if not state or state == "COMPLETED":
                state = _report_state(str(manifest.get("state")))
            detail.update(
                {
                    "manifest_state": str(manifest.get("state")),
                    "message": str(manifest.get("message") or detail.get("message", "")),
                }
            )
            if node == "coi_ml_tree":
                detail["command_seed"] = manifest.get("seed")
                detail["reported_seed"] = manifest.get("reported_seed")
                detail["seed_check"] = (
                    "unverified" if detail["reported_seed"] is None else
                    "match" if detail["command_seed"] == detail["reported_seed"] else "mismatch"
                )
            if manifest.get("convergence_status"):
                detail["convergence_status"] = str(
                    manifest["convergence_status"]
                )
        if not state and node == "marker_qc":
            qc = _json_object(run / "marker_qc" / "marker_qc_summary.json")
            if qc is not None:
                state = "FAILED" if qc.get("status") == "FAIL" else "COMPLETED"
                detail["qc_status"] = str(qc.get("status") or "")
        summaries = {
            "p_distance": (
                run
                / "coi_exploration"
                / "p_distance"
                / "p_distance_summary.json"
            ),
            "k2p_distance": (
                run / "coi_exploration" / "k2p" / "k2p_summary.json"
            ),
        }
        if not state and node in summaries and summaries[node].is_file():
            state = "COMPLETED"
        if not state:
            node_artifacts = [
                artifact
                for artifact in registry.artifacts
                if artifact.producer_step in aliases
            ]
            if any(
                artifact.status is ArtifactStatus.VALID
                for artifact in node_artifacts
            ):
                state = "COMPLETED"
            elif node_artifacts:
                state = "FAILED"
        states[node] = state or "FAILED"
        details[node] = detail
    return states, details


def write_barcode_report(
    store: ProjectStore,
    run_dir: str | Path,
    *,
    workflow_status: Mapping[str, Any] | None = None,
    dataset_snapshot: Mapping[str, Any] | object | None = None,
    selected_nodes: Iterable[str] | None = None,
    reportable_nodes: Iterable[str] | None = None,
    parameters: Mapping[str, Any] | None = None,
) -> tuple[str, Path]:
    """Write a report even when independent COI branches are partial/failed."""
    run = Path(run_dir)
    registry = _registry(store, run)
    registry.refresh_file_statuses()
    if workflow_status is not None:
        # The executor remains the owner of the persisted status file.  A
        # supplied status is used only to determine selected nodes here.
        raw_steps = workflow_status.get("steps", {})
        if selected_nodes is None and isinstance(raw_steps, Mapping):
            selected_nodes = tuple(str(value) for value in raw_steps)
    node_states, node_details = _node_states(run, registry, selected_nodes)
    snapshot = _snapshot_document(run, dataset_snapshot)
    analysis_first_report = bool(
        str(snapshot.get("analysis_id") or snapshot.get("dataset_id") or "")
    )
    selected_parameters = dict(parameters or {})
    if not selected_parameters:
        run_config = _json_object(run / "run_config.json") or {}
        raw_parameters = run_config.get("parameters", {})
        if isinstance(raw_parameters, Mapping):
            selected_parameters = dict(raw_parameters)
    selected_reportable = tuple(
        str(value)
        for value in (
            reportable_nodes
            if reportable_nodes is not None
            else selected_parameters.get("reportable_nodes", _REPORT_NODES)
        )
    )
    reportable_states: dict[str, str] = {}
    for node in selected_reportable:
        canonical = next(
            (
                name
                for name, aliases in _REPORT_NODES.items()
                if node == name or node in aliases
            ),
            node,
        )
        reportable_states[node] = node_states.get(canonical, "NOT_SELECTED")

    reported_artifacts = [
        {
            "artifact_id": artifact.artifact_id,
            "artifact_type": artifact.artifact_type,
            "producer_step": artifact.producer_step,
            "path": artifact.path,
            "sha256": artifact.output_hash,
            "status": artifact.status.value,
            "software_name": artifact.software_name,
            "software_version": artifact.software_version,
        }
        for artifact in sorted(
            registry.artifacts,
            key=lambda value: (value.producer_step, value.path),
        )
        if artifact.artifact_type not in {"barcode_report", "barcode_report_json"}
    ]
    software_versions: dict[str, list[str]] = {}
    for artifact in registry.artifacts:
        if artifact.software_name and artifact.software_version:
            software_versions.setdefault(artifact.software_name, [])
            if artifact.software_version not in software_versions[artifact.software_name]:
                software_versions[artifact.software_name].append(
                    artifact.software_version
                )
    incomplete = [
        node
        for node, state in node_states.items()
        if state not in {"COMPLETED", "NOT_SELECTED"}
    ]
    bptp_convergence_status = str(
        node_details.get("bptp", {}).get("convergence_status")
        or (
            "NOT_SELECTED"
            if node_states.get("bptp") == "NOT_SELECTED"
            else "NOT_ASSESSED"
        )
    )
    document = {
        "schema_version": 1,
        "report_type": "coi_barcode_analysis",
        "analysis_id": run.name,
        "project_id": project_identifier(store.load()),
        "dataset_id": str(snapshot.get("dataset_id") or ""),
        "scientific_scope": (
            "Exploratory single-locus evidence; not a taxonomic conclusion."
        ),
        "taxonomic_conclusion": False,
        "bptp_convergence_status": bptp_convergence_status,
        "report_state": "COMPLETED",
        "partial": bool(incomplete),
        "node_states": node_states,
        "reportable_node_states": reportable_states,
        "node_details": node_details,
        "dataset": {
            "included_sequence_ids": list(
                snapshot.get("included_sequence_ids", [])
            ),
            "excluded_sequence_ids": list(
                snapshot.get("excluded_sequence_ids", [])
            ),
            "exclusion_reasons": dict(snapshot.get("exclusion_reasons", {})),
            "markers": list(snapshot.get("markers", [])),
            "specimen_ids": list(snapshot.get("specimen_ids", [])),
            "taxon_ids": list(snapshot.get("taxon_ids", [])),
            "selection_rules": dict(snapshot.get("selection_rules", {})),
            "input_hashes": dict(snapshot.get("input_hashes", {})),
        },
        "parameters": selected_parameters,
        "software_versions": software_versions,
        "artifacts": reported_artifacts,
    }
    destination = run / "coi_exploration"
    destination.mkdir(parents=True, exist_ok=True)
    json_path = destination / "barcode_report.json"
    json_path.write_text(
        json.dumps(document, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    markdown_path = destination / "barcode_report.md"
    lines = [
        "# ARKHE COI barcode analysis report",
        "",
        "> Exploratory single-locus evidence; not a taxonomic conclusion.",
        "",
        "## Analysis status",
        "",
        "| Node | Status |",
        "|---|---|",
    ]
    lines.extend(
        f"| {node} | {state} |" for node, state in node_states.items()
    )
    lines.extend(
        (
            "",
            "## DatasetSnapshot",
            "",
            f"- Dataset ID: {document['dataset_id'] or 'legacy/unavailable'}",
            "- Included sequences: "
            + str(len(document["dataset"]["included_sequence_ids"])),
            "- Excluded sequences: "
            + str(len(document["dataset"]["excluded_sequence_ids"])),
            "- Markers: "
            + (
                ", ".join(document["dataset"]["markers"])
                if document["dataset"]["markers"]
                else "legacy/unavailable"
            ),
            "",
            "## Reproducibility",
            "",
            f"- Registered input/result artifacts: {len(reported_artifacts)}",
            f"- Partial report: {'yes' if document['partial'] else 'no'}",
            "- bPTP convergence assessment: "
            + document["bptp_convergence_status"],
        )
    )
    for software, versions in sorted(software_versions.items()):
        lines.append(f"- {software}: {', '.join(versions)}")
    lines.extend(
        (
            "",
            "Candidate partitions must be evaluated with morphology, geography, "
            "voucher provenance, and preferably independent loci.",
            "",
        )
    )
    markdown_path.write_text("\n".join(lines), encoding="utf-8")
    reported_ids = tuple(
        artifact["artifact_id"] for artifact in reported_artifacts
    )
    json_artifact = registry.register_file(
        json_path,
        "barcode_report_json",
        ArtifactClass.AUDIT,
        "barcode_report",
        gene="COI",
        parameters=(
            successful_artifact_parameters(
                {
                    "taxonomic_conclusion": False,
                    "partial": bool(incomplete),
                    "reported_artifact_ids": reported_ids,
                }
            )
            if analysis_first_report
            else {
                "taxonomic_conclusion": False,
                "partial": bool(incomplete),
                "reported_artifact_ids": reported_ids,
            }
        ),
        software_name="ARKHE",
        software_version=ARKHE_VERSION,
        human_description="Machine-readable COI barcode partial report",
        validation={
            "passed": True,
            "bptp_convergence_status": bptp_convergence_status,
            "taxonomic_conclusion": False,
        },
    )
    artifact = registry.register_file(
        markdown_path,
        "barcode_report",
        ArtifactClass.PRIMARY,
        "barcode_report",
        gene="COI",
        source_artifact_ids=(json_artifact.artifact_id,),
        parameters=(
            successful_artifact_parameters(
                {
                    "taxonomic_conclusion": False,
                    "partial": bool(incomplete),
                    "node_states": node_states,
                }
            )
            if analysis_first_report
            else {
                "taxonomic_conclusion": False,
                "partial": bool(incomplete),
                "node_states": node_states,
            }
        ),
        software_name="ARKHE",
        software_version=ARKHE_VERSION,
        human_description="COI exploratory barcode report",
        validation={
            "passed": True,
            "bptp_convergence_status": bptp_convergence_status,
            "taxonomic_conclusion": False,
        },
    )
    registry.save()
    registry.write_indexes()
    return artifact.artifact_id, markdown_path

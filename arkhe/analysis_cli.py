"""Analysis-first command line interface.

The command surface deliberately treats a project as a research-data
container and one ``runs/<analysis_id>/`` directory as an AnalysisInstance.
It does not replace the v0.6 commands; it provides the migration path:

``arkhe analysis new|list|show|resume``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .analysis_parameters import prepare_analysis_parameters
from .i18n import display_settings, translate

from .analysis_service import (
    CreatedAnalysis,
    GeneticCodeRequired,
    create_coi_analysis,
    create_multilocus_analysis,
)
from .input_standardization import FastaRecord, read_fasta
from .presets import IQTREE_PRESETS, MAFFT_PRESETS, MRBAYES_PRESETS
from .project import ProjectGeneConfig, ProjectStore, RunConfig
from .repository import SequenceRepository
from .taxa import TaxonRecord, write_taxa_tsv


ANALYSIS_TYPE_ALIASES = {
    "phylogeny": "multilocus_phylogeny",
    "multilocus": "multilocus_phylogeny",
    "multilocus_phylogeny": "multilocus_phylogeny",
    "coi": "coi_barcode",
    "barcode": "coi_barcode",
    "coi_barcode": "coi_barcode",
}
PHYLOGENY_GOALS = (
    "maximum_likelihood",
    "bayesian_inference",
    "ml_bi",
    "prepared_matrix",
)
COI_GOALS = (
    "barcode",
    "qc_only",
    "genetic_distance",
    "species_delimitation",
)
COI_MODULES = (
    "coi_aware_alignment",
    "p_distance",
    "k2p",
    "asap",
    "coi_ml_tree",
    "bptp",
)
COI_MODULE_DEFAULTS = {
    "coi_aware_alignment": True,
    "p_distance": True,
    "k2p": True,
    "asap": True,
    "coi_ml_tree": False,
    "bptp": False,
}
MARKER_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


class AnalysisCliError(ValueError):
    """Expected command-line validation failure."""


class AnalysisCliCancelled(RuntimeError):
    """Raised internally when an interactive setup is cancelled."""


@dataclass(frozen=True)
class PreparedInput:
    marker: str
    source: Path
    source_hash: str
    source_payload: bytes
    records: tuple[FastaRecord, ...]


@dataclass(frozen=True)
class NewAnalysisRequest:
    analysis_type: str
    analysis_goal: str
    project_root: Path
    project_name: str
    create_project: bool
    inputs: tuple[str, ...]
    bootstrap_repository: bool
    markers: tuple[str, ...]
    taxon_ids: tuple[str, ...]
    sequence_ids: tuple[str, ...]
    excluded_sequence_ids: dict[str, str]
    modules: dict[str, bool]
    analysis_id: str | None
    outgroup: str | None = None
    parameters: dict[str, Any] = field(default_factory=dict)
    presets: dict[str, str] = field(default_factory=dict)
    resource_preset: str | None = None


def _canonical_marker(value: str) -> str:
    marker = str(value).strip()
    if marker.upper() in {"COI", "CO1", "COX1"}:
        return "COI"
    if not MARKER_RE.fullmatch(marker):
        raise AnalysisCliError(
            f"Invalid marker {value!r}; use letters, digits, '.', '_' or '-'"
        )
    return marker.upper() if marker.upper() in {"12S", "16S", "18S", "28S"} else marker


def _load_parameters(path_value: str | None) -> dict[str, Any]:
    if not path_value:
        return {}

    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise AnalysisCliError(f"Duplicate key in parameter JSON: {key}")
            result[key] = value
        return result

    def invalid_constant(value):
        raise AnalysisCliError(f"Non-finite value in parameter JSON: {value}")

    path = Path(path_value).expanduser().resolve()
    try:
        parameters = json.loads(
            path.read_text(encoding="utf-8"),
            object_pairs_hook=unique_object,
            parse_constant=invalid_constant,
        )
    except (OSError, ValueError) as error:
        raise AnalysisCliError(f"Could not load --parameters {path}: {error}") from error
    if not isinstance(parameters, dict):
        raise AnalysisCliError("--parameters must contain a JSON object")
    return parameters


def _split_values(values: Iterable[str] | None) -> tuple[str, ...]:
    result: list[str] = []
    for raw in values or ():
        for item in str(raw).split(","):
            text = item.strip()
            if text and text not in result:
                result.append(text)
    return tuple(result)


def _parse_assignments(
    values: Iterable[str] | None,
    *,
    label: str,
    canonicalize_key: bool = False,
) -> dict[str, str]:
    result: dict[str, str] = {}
    for raw in values or ():
        if "=" not in str(raw):
            raise AnalysisCliError(f"{label} must use KEY=VALUE: {raw!r}")
        raw_key, raw_value = str(raw).split("=", 1)
        key = (
            _canonical_marker(raw_key)
            if canonicalize_key
            else raw_key.strip()
        )
        value = raw_value.strip()
        if not key or not value:
            raise AnalysisCliError(f"{label} requires non-empty KEY=VALUE")
        folded = key.casefold() if canonicalize_key else key
        if folded in {
            existing.casefold() if canonicalize_key else existing
            for existing in result
        }:
            raise AnalysisCliError(f"Duplicate {label} key: {key}")
        result[key] = value
    return result


def _prepare_inputs(values: Iterable[str]) -> tuple[PreparedInput, ...]:
    assignments = _parse_assignments(
        values,
        label="--input",
        canonicalize_key=True,
    )
    if not assignments:
        raise AnalysisCliError(
            "A new project requires at least one --input MARKER=PATH"
        )
    prepared: list[PreparedInput] = []
    for marker, raw_path in assignments.items():
        source = Path(raw_path).expanduser().resolve()
        if not source.is_file() or source.is_symlink():
            raise AnalysisCliError(f"Input FASTA is missing or unsafe: {source}")
        try:
            payload = source.read_bytes()
            records = read_fasta(source)
        except OSError as error:
            raise AnalysisCliError(f"Could not read input FASTA: {source}") from error
        prepared.append(
            PreparedInput(
                marker=marker,
                source=source,
                source_hash=hashlib.sha256(payload).hexdigest(),
                source_payload=payload,
                records=records,
            )
        )
    return tuple(prepared)


def _marker_type(marker: str) -> str:
    key = marker.upper()
    if key == "COI":
        return "protein-coding"
    if key in {"12S", "16S", "18S", "28S"}:
        return "rDNA"
    return "other"


def _render_normalized_fasta(records: Sequence[FastaRecord]) -> bytes:
    lines: list[str] = []
    for record in records:
        lines.extend((f">{record.taxon_id}", record.sequence))
    return ("\n".join(lines) + "\n").encode("utf-8")


def _write_bytes_atomic(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def _create_project_with_inputs(
    root: Path,
    project_name: str,
    inputs: Iterable[str],
    outgroup: str | None = None,
) -> ProjectStore:
    prepared = _prepare_inputs(inputs)
    taxa = sorted({record.taxon_id for item in prepared for record in item.records})
    if outgroup and outgroup not in taxa:
        raise AnalysisCliError(f"--outgroup not found in input taxa: {outgroup}")
    if not project_name.strip():
        raise AnalysisCliError("A new project requires a non-empty project name")
    if (root / "project.json").exists():
        raise AnalysisCliError(f"Project already exists: {root}")
    if (root / "repository" / "current.json").exists():
        raise AnalysisCliError(
            "Refusing to create a project over an existing sequence repository: "
            f"{root}"
        )

    genes = tuple(
        ProjectGeneConfig(
            gene_name=item.marker,
            input_file=f"input/raw/{item.marker}.fasta",
            marker_type=_marker_type(item.marker),
        )
        for item in prepared
    )
    destinations: list[Path] = []
    for item in prepared:
        destinations.extend(
            (
                root / "input" / "raw" / f"{item.marker}.fasta",
                root
                / "input"
                / "original"
                / f"{item.marker}.{item.source_hash[:12]}.{item.source.name}",
            )
        )
    conflicts = [path for path in destinations if path.exists()]
    if conflicts:
        raise AnalysisCliError(
            "Refusing to overwrite existing project input: "
            + ", ".join(str(path) for path in conflicts)
        )

    store = ProjectStore(root)
    store.create(project_name.strip(), genes=genes)
    if outgroup:
        write_taxa_tsv(store.taxon_metadata_path(), (
            TaxonRecord(taxon, taxon, "outgroup" if taxon == outgroup else "ingroup", "no") for taxon in taxa
        ))
        store.update(biological_outgroups=(outgroup,), rooting_reference=outgroup)
    for item in prepared:
        _write_bytes_atomic(
            root / "input" / "raw" / f"{item.marker}.fasta",
            _render_normalized_fasta(item.records),
        )
        _write_bytes_atomic(
            root
            / "input"
            / "original"
            / f"{item.marker}.{item.source_hash[:12]}.{item.source.name}",
            item.source_payload,
        )
    store.update(
        input_sources=tuple(str(item.source) for item in prepared)
    )
    SequenceRepository(root).bootstrap_project(store.load())
    return store


def _normalize_analysis_type(value: str) -> str:
    try:
        return ANALYSIS_TYPE_ALIASES[str(value).strip().casefold()]
    except KeyError as error:
        raise AnalysisCliError(
            "Unsupported analysis type. Choose multilocus_phylogeny or coi_barcode."
        ) from error


def _normalize_goal(analysis_type: str, value: str | None) -> str:
    goal = str(value or "").strip()
    if not goal:
        return "ml_bi" if analysis_type == "multilocus_phylogeny" else "barcode"
    allowed = (
        PHYLOGENY_GOALS
        if analysis_type == "multilocus_phylogeny"
        else COI_GOALS
    )
    if goal not in allowed:
        raise AnalysisCliError(
            f"Unsupported goal {goal!r} for {analysis_type}; "
            + ", ".join(allowed)
        )
    return goal


def _modules_from_options(options: argparse.Namespace) -> dict[str, bool]:
    modules_text = str(options.modules or "").strip()
    explicit_switches = {
        key: getattr(options, key)
        for key in COI_MODULES
        if getattr(options, key) is not None
    }
    if modules_text:
        requested = {
            value.strip().replace("-", "_")
            for value in modules_text.split(",")
            if value.strip()
        }
        unknown = requested - set(COI_MODULES)
        if unknown:
            raise AnalysisCliError(
                "Unknown COI modules: " + ", ".join(sorted(unknown))
            )
        result = {key: key in requested for key in COI_MODULES}
        if any(
            result[key]
            for key in ("p_distance", "k2p", "asap", "coi_ml_tree", "bptp")
        ) and "coi_aware_alignment" not in requested:
            result["coi_aware_alignment"] = True
    elif explicit_switches:
        result = dict(COI_MODULE_DEFAULTS)
    else:
        return {}
    result.update(explicit_switches)
    return result


def _modules_for_goal(
    analysis_goal: str,
    selected: Mapping[str, bool],
) -> dict[str, bool]:
    if selected:
        return dict(selected)
    if analysis_goal == "qc_only":
        return {key: False for key in COI_MODULES}
    if analysis_goal == "genetic_distance":
        return {
            "coi_aware_alignment": True,
            "p_distance": True,
            "k2p": True,
            "asap": False,
            "coi_ml_tree": False,
            "bptp": False,
        }
    if analysis_goal == "species_delimitation":
        return {
            "coi_aware_alignment": True,
            "p_distance": False,
            "k2p": False,
            "asap": True,
            "coi_ml_tree": False,
            "bptp": False,
        }
    return {}


def _add_module_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--modules",
        help=(
            "Comma-separated COI nodes: coi_aware_alignment,p_distance,"
            "k2p,asap,coi_ml_tree,bptp"
        ),
    )
    for name in COI_MODULES:
        label = name.replace("_", "-")
        group = parser.add_mutually_exclusive_group()
        group.add_argument(
            f"--{label}",
            dest=name,
            action="store_true",
            default=None,
        )
        group.add_argument(
            f"--no-{label}",
            dest=name,
            action="store_false",
        )


def _new_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="arkhe analysis new",
        description=(
            "Create one AnalysisInstance after choosing its scientific goal "
            "and DatasetSnapshot."
        ),
    )
    parser.add_argument(
        "--type",
        dest="analysis_type",
        help="multilocus_phylogeny or coi_barcode",
    )
    parser.add_argument("--goal", help="Scientific goal for this analysis type (for example ml_bi or qc_only)")
    parser.add_argument("--project-root")
    parser.add_argument("--project-name")
    parser.add_argument(
        "--create-project",
        action="store_true",
        help="Require creation of a new research project container",
    )
    parser.add_argument(
        "--input",
        action="append",
        default=[],
        metavar="MARKER=PATH",
        help="Project input for a new project; repeat for multiple markers",
    )
    parser.add_argument(
        "--bootstrap-repository",
        action="store_true",
        help=(
            "Explicitly import an existing v0.6 project's configured FASTA "
            "files into its sequence repository"
        ),
    )
    parser.add_argument("--marker", action="append", default=[], help="Include this marker in the dataset; repeat to select several")
    parser.add_argument("--taxon", action="append", default=[], help="Include this taxon ID in the dataset; repeat to select several")
    parser.add_argument("--sequence-id", action="append", default=[], help="Include this repository sequence ID; repeat to select several")
    parser.add_argument(
        "--exclude-sequence",
        action="append",
        default=[],
        metavar="SEQUENCE_ID=REASON",
    )
    parser.add_argument("--analysis-id")
    parser.add_argument("--outgroup", metavar="TAXON", help="Use this selected taxon as the phylogeny rooting reference")
    parser.add_argument(
        "--parameters", metavar="JSON_FILE",
        help=("Scientific parameter groups, e.g. iqtree, mrbayes, coi, marker_qc; "
              "custom IQ-TREE/MrBayes values select CUSTOM automatically"),
    )
    parser.add_argument("--mafft-preset", type=str.upper, choices=tuple(MAFFT_PRESETS))
    parser.add_argument("--iqtree-preset", type=str.upper, choices=(*IQTREE_PRESETS, "CUSTOM"))
    parser.add_argument("--mrbayes-preset", type=str.upper, choices=(*MRBAYES_PRESETS, "CUSTOM"))
    parser.add_argument(
        "--resource-preset", type=str.upper,
        help="IQ-TREE thread limit: AUTO (default), MAX_8, MAX_12, MAX_16 or CUSTOM_N",
    )
    parser.add_argument(
        "--genetic-code", type=int,
        help=translate("code_guide"),
    )
    _add_module_options(parser)
    return parser


def _prompt(label: str, *, default: str = "") -> str:
    suffix = f" [{default}]" if default else ""
    try:
        value = input(f"{label}{suffix}: ").strip()
    except EOFError as error:
        raise AnalysisCliCancelled from error
    if value.casefold() in {"q", "quit", "exit", "0"}:
        raise AnalysisCliCancelled
    return value or default


def _choose(title: str, options: Sequence[tuple[str, str]]) -> str:
    print(title)
    for index, (_value, label) in enumerate(options, start=1):
        print(f"  {index}. {label}")
    selected = _prompt("Select")
    try:
        position = int(selected) - 1
        return options[position][0]
    except (ValueError, IndexError) as error:
        raise AnalysisCliError(f"Invalid selection: {selected!r}") from error


def _interactive_request() -> NewAnalysisRequest:
    # The ordering is intentional and tested: scientific intent first.
    analysis_type = _choose(
        "Analysis goal — choose the kind of question first",
        (
            ("multilocus_phylogeny", "Multilocus phylogeny"),
            ("coi_barcode", "COI barcode analysis"),
        ),
    )
    if analysis_type == "multilocus_phylogeny":
        goal = _choose(
            "Phylogeny goal",
            (
                ("maximum_likelihood", "Maximum likelihood"),
                ("bayesian_inference", "Bayesian inference"),
                ("ml_bi", "Maximum likelihood + Bayesian inference"),
                ("prepared_matrix", "Prepared matrix only"),
            ),
        )
    else:
        goal = _choose(
            "COI analysis goal",
            (
                ("barcode", "Barcode QC, distance and selected delimitation"),
                ("qc_only", "Marker QC only"),
                ("genetic_distance", "Genetic distance"),
                ("species_delimitation", "Species delimitation"),
            ),
        )

    project_mode = _choose(
        "Project/data container",
        (
            ("existing", "Use an existing project"),
            ("new", "Create a new project"),
        ),
    )
    root = Path(_prompt("Project root")).expanduser().resolve()
    project_name = ""
    inputs: list[str] = []
    bootstrap = False
    if project_mode == "new":
        project_name = _prompt("Project name", default=root.name)
        print("Dataset input (MARKER=FASTA); submit an empty line when complete")
        while True:
            value = _prompt("Input", default="__DONE__")
            if value == "__DONE__":
                break
            inputs.append(value)
        if not inputs:
            raise AnalysisCliError("A new project requires at least one FASTA")
    else:
        store = ProjectStore(root)
        project = store.load()
        repository = SequenceRepository(root)
        if not repository.initialized:
            answer = _prompt(
                "This v0.6 project has no sequence repository. "
                "Type yes to bootstrap its configured FASTA files",
                default="no",
            )
            if answer.casefold() not in {"y", "yes"}:
                raise AnalysisCliError(
                    "Repository bootstrap was not authorized; no files were changed"
                )
            repository.bootstrap_project(project)
            bootstrap = True
        _print_repository_inventory(repository)

    markers = _split_values(
        (_prompt("Dataset markers (comma separated; blank = automatic)"),)
    )
    taxon_ids = _split_values(
        (_prompt("Dataset taxon IDs (comma separated; blank = all)"),)
    )
    sequence_ids = _split_values(
        (_prompt("Dataset sequence IDs (comma separated; blank = all)"),)
    )
    exclusions = _parse_assignments(
        _split_values(
            (
                _prompt(
                    "Excluded sequences as ID=reason "
                    "(comma separated; blank = none)"
                ),
            )
        ),
        label="excluded sequence",
    )
    modules: dict[str, bool] = {}
    if analysis_type == "coi_barcode":
        default_modules = {
            "qc_only": "",
            "genetic_distance": "p_distance,k2p",
            "species_delimitation": "asap",
        }.get(goal, "p_distance,k2p,asap")
        module_text = _prompt(
            "COI modules (comma separated)",
            default=default_modules or "__NONE__",
        )
        if module_text != "__NONE__":
            holder = argparse.Namespace(
                modules=module_text,
                **{key: None for key in COI_MODULES},
            )
            modules = _modules_from_options(holder)
        modules = _modules_for_goal(goal, modules)
    analysis_id = _prompt("Analysis ID (blank = generated)", default="__AUTO__")
    return NewAnalysisRequest(
        analysis_type=analysis_type,
        analysis_goal=goal,
        project_root=root,
        project_name=project_name,
        create_project=project_mode == "new",
        inputs=tuple(inputs),
        bootstrap_repository=bootstrap,
        markers=markers,
        taxon_ids=taxon_ids,
        sequence_ids=sequence_ids,
        excluded_sequence_ids=exclusions,
        modules=modules,
        analysis_id=None if analysis_id == "__AUTO__" else analysis_id,
    )


def _request_from_options(options: argparse.Namespace) -> NewAnalysisRequest:
    if not options.analysis_type:
        raise AnalysisCliError(
            "Non-interactive creation requires --type; run "
            "'arkhe analysis new' without options for guided setup"
        )
    analysis_type = _normalize_analysis_type(options.analysis_type)
    analysis_goal = _normalize_goal(analysis_type, options.goal)
    root = Path(options.project_root or Path.cwd()).expanduser().resolve()
    exclusions = _parse_assignments(
        options.exclude_sequence,
        label="--exclude-sequence",
    )
    parameters = _load_parameters(options.parameters)
    if options.genetic_code is not None:
        coi = parameters.get("coi", {})
        if not isinstance(coi, dict):
            raise AnalysisCliError("parameters.coi must be an object")
        if "genetic_code" in coi and type(coi["genetic_code"]) is not int:
            raise AnalysisCliError("parameters.coi.genetic_code must be an integer")
        if "genetic_code" in coi and coi["genetic_code"] != options.genetic_code:
            raise AnalysisCliError("--genetic-code conflicts with parameters.coi.genetic_code")
        parameters["coi"] = {**coi, "genetic_code": options.genetic_code}
    presets = {
        name: getattr(options, f"{name}_preset")
        for name in ("mafft", "iqtree", "mrbayes")
        if getattr(options, f"{name}_preset") is not None
    }
    modules = _modules_from_options(options)
    if analysis_type == "multilocus_phylogeny" and modules:
        raise AnalysisCliError("COI module switches require --type coi_barcode")
    try:
        prepare_analysis_parameters(
            analysis_type, analysis_goal, parameters,
            modules=_modules_for_goal(analysis_goal, modules), presets=presets, resource_preset=options.resource_preset,
        )
    except ValueError as error:
        raise AnalysisCliError(str(error)) from error
    return NewAnalysisRequest(
        analysis_type=analysis_type,
        analysis_goal=analysis_goal,
        project_root=root,
        project_name=str(options.project_name or root.name),
        create_project=bool(options.create_project),
        inputs=tuple(options.input),
        bootstrap_repository=bool(options.bootstrap_repository),
        markers=tuple(_canonical_marker(value) for value in _split_values(options.marker)),
        taxon_ids=_split_values(options.taxon),
        sequence_ids=_split_values(options.sequence_id),
        excluded_sequence_ids=exclusions,
        modules=_modules_for_goal(
            analysis_goal,
            modules,
        ),
        analysis_id=options.analysis_id,
        outgroup=options.outgroup,
        parameters=parameters,
        presets=presets,
        resource_preset=options.resource_preset,
    )


def _print_repository_inventory(repository: SequenceRepository) -> None:
    _specimens, sequences = repository.load_records()
    markers = sorted({item.marker for item in sequences}, key=str.casefold)
    taxa = {item.taxon_id for item in sequences if item.taxon_id is not None}
    print(
        "Repository: "
        f"{len(sequences)} sequences, {len(taxa)} taxa, "
        f"markers={','.join(markers) or 'none'}"
    )


def _open_or_create_store(request: NewAnalysisRequest) -> ProjectStore:
    root = request.project_root
    project_exists = (root / "project.json").is_file()
    if request.create_project and project_exists:
        raise AnalysisCliError(
            f"--create-project was requested but a project already exists: {root}"
        )
    if request.inputs and project_exists:
        raise AnalysisCliError(
            "Refusing --input for an existing project. Import data through "
            "Project/data management so an initialized repository is never "
            "silently overwritten."
        )
    if request.create_project or not project_exists:
        return _create_project_with_inputs(
            root,
            request.project_name,
            request.inputs,
            request.outgroup,
        )

    store = ProjectStore(root)
    project = store.load()
    repository = SequenceRepository(root)
    if not repository.initialized:
        if not request.bootstrap_repository:
            raise AnalysisCliError(
                "This v0.6 project has no sequence repository. Re-run with "
                "--bootstrap-repository to explicitly import ProjectConfig "
                "FASTA inputs."
            )
        repository.bootstrap_project(project)
    elif request.bootstrap_repository:
        print(
            "Repository is already initialized; bootstrap requested no "
            "replacement and made no repository change."
        )
    return store


def _create_analysis(request: NewAnalysisRequest, *, guided: bool = False) -> CreatedAnalysis:
    if request.outgroup and request.analysis_type != "multilocus_phylogeny":
        raise AnalysisCliError("--outgroup requires a multilocus phylogeny")
    if request.outgroup and request.taxon_ids and request.outgroup not in request.taxon_ids:
        raise AnalysisCliError("--outgroup must be included by --taxon")
    # Also validate guided/API-created requests before project creation/bootstrap.
    try:
        prepare_analysis_parameters(
            request.analysis_type, request.analysis_goal, request.parameters,
            modules=request.modules, presets=request.presets, resource_preset=request.resource_preset,
        )
    except ValueError as error:
        raise AnalysisCliError(str(error)) from error
    if request.analysis_type == "coi_barcode" and request.markers and {
        _canonical_marker(value).upper() for value in request.markers
    } != {"COI"}:
        raise AnalysisCliError(
            "COI barcode analysis selects COI automatically and cannot include other markers"
        )
    if request.inputs:
        input_markers = {
            marker.casefold()
            for marker in _parse_assignments(
                request.inputs,
                label="--input",
                canonicalize_key=True,
            )
        }
        selected_markers = {
            _canonical_marker(value).casefold() for value in request.markers
        } or input_markers
        if not selected_markers <= input_markers:
            raise AnalysisCliError("Selected markers are absent from the new project inputs")
        if request.analysis_type == "coi_barcode" and "coi" not in input_markers:
            raise AnalysisCliError(
                "A new COI barcode project requires a COI=PATH input"
            )
        if "coi" in request.parameters and "coi" not in selected_markers:
            raise AnalysisCliError("COI settings require a selected COI marker")
        if not (request.project_root / "project.json").exists() and "coi" in selected_markers and "genetic_code" not in request.parameters.get("coi", {}):
            if not guided:
                raise AnalysisCliError(translate("code_guide"))
            request.parameters.setdefault("coi", {})["genetic_code"] = int(_prompt(translate("code_guide")))
    store = _open_or_create_store(request)
    if request.analysis_type == "coi_barcode":
        return create_coi_analysis(
            store,
            analysis_goal=request.analysis_goal,
            analysis_id=request.analysis_id,
            modules=request.modules,
            taxon_ids=request.taxon_ids or None,
            sequence_ids=request.sequence_ids or None,
            excluded_sequence_ids=request.excluded_sequence_ids or None,
            parameters=request.parameters,
            presets=request.presets,
            resource_preset=request.resource_preset,
        )
    return create_multilocus_analysis(
        store,
        outgroup=request.outgroup,
        analysis_goal=request.analysis_goal,
        analysis_id=request.analysis_id,
        markers=request.markers or None,
        taxon_ids=request.taxon_ids or None,
        sequence_ids=request.sequence_ids or None,
        excluded_sequence_ids=request.excluded_sequence_ids or None,
        parameters=request.parameters,
        presets=request.presets,
        resource_preset=request.resource_preset,
    )


def _print_created(created: CreatedAnalysis) -> None:
    print("AnalysisInstance created")
    print(f"Analysis ID: {created.analysis_id}")
    print(f"Analysis type: {created.project_run.analysis_type}")
    print(f"Analysis goal: {created.project_run.analysis_goal}")
    print(f"Dataset ID: {created.dataset_snapshot.dataset_id}")
    print(
        "Dataset: "
        f"{len(created.dataset_snapshot.included_sequence_ids)} included, "
        f"{len(created.dataset_snapshot.excluded_sequence_ids)} excluded"
    )
    print(f"Directory: {created.project_run.run_dir}")
    effective = created.resolved_workflow.resolved_parameters
    print("Effective scientific settings (frozen with this analysis):")
    print(json.dumps(
        display_settings({key: effective[key] for key in ("mafft", "iqtree", "mrbayes", "coi", "resource", "modules") if key in effective}),
        ensure_ascii=False, indent=2, sort_keys=True,
    ))
    print(f"Result label: {created.workflow_source.result_label}; completion alone is not scientific validation")
    if created.project_run.analysis_type == "multilocus_phylogeny":
        if created.workflow_source.rooting_reference:
            print(f"Rooting reference: {created.workflow_source.rooting_reference}")
        elif not created.workflow_source.biological_outgroups:
            print(translate("no_outgroup"))
    print("Execution: NOT_STARTED (creation is side-effect bounded)")
    print(
        "Next: arkhe analysis resume "
        f"{created.analysis_id} --project-root {created.project_run.project_root}"
    )


def _compatibility_label(run: object) -> str:
    config = getattr(run, "config", None)
    if config is None:
        return "legacy-directory"
    if isinstance(config, RunConfig):
        return "v1-adapter"
    return "v2-native"


def _list_analyses(project_root: Path) -> int:
    store = ProjectStore(project_root)
    project = store.load()
    summaries = store.list_analyses()
    print(f"ARKHE analyses: {project.project_name}")
    print(f"Project: {store.project_root}")
    if not summaries:
        print("No saved analyses.")
        return 0
    for summary in summaries:
        run = store.open_analysis(summary.analysis_id)
        print(
            f"- {summary.analysis_id} | {summary.analysis_type} | "
            f"{summary.analysis_goal} | {summary.execution_state.upper()} | "
            f"{_compatibility_label(run)} | dataset={summary.dataset_id or 'unresolved'}"
        )
    return 0


def _show_analysis(project_root: Path, analysis_id: str) -> int:
    store = ProjectStore(project_root)
    store.load()
    run = store.open_analysis(analysis_id)
    view = run.analysis_config
    print("ARKHE AnalysisInstance")
    print(f"Analysis ID: {run.analysis_id}")
    print(f"Compatibility: {_compatibility_label(run)}")
    print(f"Status: {run.status}")
    print(f"Directory: {run.analysis_dir}")
    if view is None:
        print("Analysis type: legacy_unknown")
        print("Dataset provenance: unresolved")
        return 0
    print(f"Project ID: {view.project_id}")
    print(f"Analysis type: {view.analysis_type}")
    print(f"Analysis goal: {view.analysis_goal}")
    print(f"Dataset ID: {view.dataset_id}")
    print(f"Workflow ID: {view.workflow_id}")
    print("Saved legacy overrides:" if isinstance(run.config, RunConfig) else "Requested settings:")
    print(json.dumps(display_settings(view.parameters), ensure_ascii=False, indent=2, sort_keys=True))
    if run.dataset_snapshot is not None or all((run.analysis_dir / name).is_file() for name in ("workflow.original.yaml", "workflow.resolved.json")):
        from .workflow_schema import load_run_workflow
        effective = load_run_workflow(run.analysis_dir).resolved_parameters
    else:
        effective = run.config.overrides.get("resolved_parameters") if run.config else None
    print("Effective settings (frozen):")
    print(json.dumps(display_settings(dict(effective)), ensure_ascii=False, indent=2, sort_keys=True)
          if effective is not None else "Not recorded in this legacy analysis.")
    snapshot = run.dataset_snapshot
    if snapshot is None:
        print("Dataset provenance: unresolved (v1 read-only adapter)")
    else:
        print(f"Dataset hash: {snapshot.dataset_hash}")
        print(f"Repository revision: {snapshot.repository_revision}")
        print(f"Markers: {', '.join(snapshot.markers)}")
        print(f"Included sequences: {len(snapshot.included_sequence_ids)}")
        print(f"Excluded sequences: {len(snapshot.excluded_sequence_ids)}")
        for sequence_id in snapshot.excluded_sequence_ids:
            print(
                f"  - {sequence_id}: "
                f"{snapshot.exclusion_reasons.get(sequence_id, 'unspecified')}"
            )
    return 0


def _resume_analysis(arguments: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(prog="arkhe analysis resume")
    parser.add_argument("analysis_id", nargs="?")
    parser.add_argument("--project-root", default=str(Path.cwd()))
    parser.add_argument("--non-interactive", "--batch", action="store_true")
    parser.add_argument("--retry-failed", action="store_true")
    options = parser.parse_args(list(arguments))
    delegated: list[str] = []
    if options.analysis_id:
        delegated.append(options.analysis_id)
    delegated.extend(("--project-root", str(Path(options.project_root).expanduser())))
    from .application import run_noninteractive_command

    delegated.append("--non-interactive")
    if options.retry_failed:
        delegated.append("--retry-failed")
    return run_noninteractive_command(delegated, resume_only=True, check_tools=True)


def analysis_cli(arguments: Sequence[str] | None = None) -> int:
    """Run the public ``arkhe analysis`` command."""
    parser = argparse.ArgumentParser(
        prog="arkhe analysis",
        description="Create and inspect analysis-first Arkhe work units.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser(
        "new",
        add_help=False,
        help="Choose an analysis goal, project and DatasetSnapshot",
    )
    list_parser = subparsers.add_parser("list", help="List v1 and v2 analyses")
    list_parser.add_argument("--project-root", default=str(Path.cwd()))
    show_parser = subparsers.add_parser("show", help="Inspect one analysis")
    show_parser.add_argument("analysis_id")
    show_parser.add_argument("--project-root", default=str(Path.cwd()))
    subparsers.add_parser(
        "resume",
        add_help=False,
        help="Continue an existing AnalysisInstance",
    )

    values = list(arguments or ())
    if values and values[0] == "new":
        new_arguments = values[1:]
        try:
            if not new_arguments:
                request = _interactive_request()
            else:
                request = _request_from_options(_new_parser().parse_args(new_arguments))
            try:
                created = _create_analysis(request, guided=not new_arguments)
            except GeneticCodeRequired as error:
                if new_arguments:
                    raise
                request.parameters.setdefault("coi", {})["genetic_code"] = int(_prompt(str(error)))
                created = _create_analysis(request)
        except AnalysisCliCancelled:
            print("Analysis creation cancelled; no AnalysisInstance was created.")
            return 0
        _print_created(created)
        return 0
    if values and values[0] == "resume":
        return _resume_analysis(values[1:])

    options = parser.parse_args(values)
    if options.command == "list":
        return _list_analyses(
            Path(options.project_root).expanduser().resolve()
        )
    if options.command == "show":
        return _show_analysis(
            Path(options.project_root).expanduser().resolve(),
            options.analysis_id,
        )
    raise AnalysisCliError("Choose new, list, show or resume")


__all__ = ["AnalysisCliError", "analysis_cli"]

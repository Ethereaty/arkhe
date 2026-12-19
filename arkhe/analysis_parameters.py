"""Validate analysis-first scientific choices before creating any project files."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Mapping

from .asap import ASAP_DISTANCE_MODELS
from .coi import SUPPORTED_GENETIC_CODES
from .presets import (
    IQTREE_PRESETS,
    MAFFT_PRESETS,
    MRBAYES_PRESETS,
    preset_to_dict,
    validate_iqtree_custom,
    validate_mrbayes_custom,
)
from .resource_settings import make_iqtree_resource_setting


class AnalysisParameterError(ValueError):
    """A requested setting cannot be used by the selected analysis."""


@dataclass(frozen=True)
class PreparedAnalysisParameters:
    parameters: dict[str, Any]
    presets: dict[str, str]
    resource_preset: str
    result_label: str


def _mapping(value: object, label: str) -> dict[str, Any]:
    if not isinstance(value, Mapping) or any(not isinstance(k, str) for k in value):
        raise AnalysisParameterError(f"{label} must be an object with string keys")
    return dict(value)


def _known_keys(values: Mapping[str, Any], allowed: set[str], label: str) -> None:
    unknown = set(values) - allowed
    if unknown:
        raise AnalysisParameterError(f"Unknown {label}: {', '.join(sorted(unknown))}")


def _integer(value: object, label: str) -> None:
    # JSON booleans and fractional numbers must not silently become counts.
    if type(value) is not int:
        raise AnalysisParameterError(f"{label} must be an integer")


BARCODE_FIELDS = {
    "p_distance": {"missing_policy"},
    "k2p": {"missing_policy"},
    "asap": {"executable", "distance_model"},
    "coi_tree": {"executable", "model", "seed", "threads", "ufboot"},
    "bptp": {"executable", "mcmc_generations", "thinning", "seed", "burnin",
             "starting_method", "reroot_longest_branch", "remove_outgroups",
             "outgroup_sequence_ids", "source_revision"},
}


def validate_barcode_settings(
    parameters: Mapping[str, Any], modules: Mapping[str, bool] | None = None,
    *, frozen: bool = False,
) -> None:
    """Reject unsupported policies before freezing, and guard old plans at execution."""
    if modules is not None:
        _known_keys(modules, {"p_distance", "k2p", "asap", "coi_ml_tree", "bptp",
                              "coi_aware_alignment", "marker_qc"}, "COI module")
        if any(type(flag) is not bool for flag in modules.values()):
            raise AnalysisParameterError("COI module selections must be boolean")
    for group, allowed in BARCODE_FIELDS.items():
        if group not in parameters:
            continue
        opts = _mapping(parameters[group], group)
        key = "coi_ml_tree" if group == "coi_tree" else group
        if modules is not None:
            active = modules.get(key, key not in {"coi_ml_tree", "bptp"})
            if key == "coi_ml_tree" and modules.get("bptp"):
                active = True
            if not active:
                if frozen:
                    continue  # resolved plans contain defaults for inactive nodes
                raise AnalysisParameterError(f"{group} settings require the corresponding module")
        _known_keys(opts, allowed, f"{group} parameters")
        for name, value in opts.items():
            label = f"{group}.{name}"
            if name in {"executable", "source_revision", "model"}:
                if not isinstance(value, str) or (name == "model" and not value.strip()):
                    raise AnalysisParameterError(f"Invalid string for {label}")
            elif name in {"seed", "ufboot", "mcmc_generations", "thinning"}:
                _integer(value, label)
                if name == "ufboot":
                    if value != 0 and value < 1000:
                        raise AnalysisParameterError("coi_tree.ufboot requires 0 or at least 1000")
                elif value <= 0 or (name == "seed" and value > 2_147_483_647):
                    raise AnalysisParameterError(f"Out of range: {label}")
            elif name in {"reroot_longest_branch", "remove_outgroups"}:
                if type(value) is not bool:
                    raise AnalysisParameterError(f"{label} must be boolean")
            elif name == "threads":
                if value != "AUTO" and not (
                    type(value) is int and value > 0 or
                    isinstance(value, str) and value.isascii() and value.isdigit() and int(value) > 0
                ):
                    raise AnalysisParameterError("coi_tree.threads requires AUTO or a positive integer")
            elif name == "missing_policy" and value != "pairwise_deletion_non_acgt":
                raise AnalysisParameterError(f"{label} only supports pairwise_deletion_non_acgt")
            elif name == "distance_model" and (
                not isinstance(value, str) or value not in ASAP_DISTANCE_MODELS
            ):
                raise AnalysisParameterError("Unsupported ASAP distance_model")
            elif name == "starting_method" and value not in ("H0", "H1", "H2", "H3"):
                raise AnalysisParameterError("Invalid bPTP starting_method")
            elif name == "burnin" and (type(value) not in (int, float) or not 0 <= value < 1):
                raise AnalysisParameterError("bptp.burnin must be in [0, 1)")
            elif name == "outgroup_sequence_ids":
                if (not isinstance(value, (list, tuple))
                        or any(not isinstance(x, str) or not x.strip() or x.strip() != x for x in value)
                        or len(set(value)) != len(value)):
                    raise AnalysisParameterError("Invalid bPTP outgroup identifiers")
        if opts.get("remove_outgroups") and not opts.get("outgroup_sequence_ids"):
            raise AnalysisParameterError("Removing outgroups requires explicit identifiers")
        if group == "bptp" and opts.get("thinning", 100) > opts.get("mcmc_generations", 100000):
            raise AnalysisParameterError("bptp.thinning exceeds the chain length")


def prepare_analysis_parameters(
    analysis_type: str,
    analysis_goal: str,
    parameters: Mapping[str, Any] | None = None,
    *,
    presets: Mapping[str, str] | None = None,
    resource_preset: str | None = None,
    modules: Mapping[str, bool] | None = None,
) -> PreparedAnalysisParameters:
    supplied = _mapping(parameters if parameters is not None else {}, "parameters")
    selected = _mapping(presets if presets is not None else {}, "presets")
    _known_keys(selected, {"mafft", "iqtree", "mrbayes"}, "presets")
    if any(not isinstance(value, str) for value in selected.values()):
        raise AnalysisParameterError("Preset names must be strings")
    selected = {key: value.strip().upper() for key, value in selected.items()}
    mafft = selected.get("mafft", "AUTO")
    if mafft not in MAFFT_PRESETS:
        raise AnalysisParameterError(f"Unknown MAFFT preset: {mafft}")
    selected["mafft"] = mafft

    if analysis_type == "multilocus_phylogeny":
        _known_keys(supplied, {"iqtree", "mrbayes", "coi", "marker_qc", "random_seed"}, "parameter groups")
        if "random_seed" in supplied:
            _integer(supplied["random_seed"], "random_seed")
            if not 1 <= supplied["random_seed"] <= 2_147_483_647:
                raise AnalysisParameterError("random_seed must be between 1 and 2147483647")
        active = {
            "iqtree": analysis_goal in {"maximum_likelihood", "ml_bi"},
            "mrbayes": analysis_goal in {"bayesian_inference", "ml_bi"},
        }
        for name, catalog in (("iqtree", IQTREE_PRESETS), ("mrbayes", MRBAYES_PRESETS)):
            explicit_preset = selected.get(name)
            if not active[name] and (name in supplied or explicit_preset is not None):
                raise AnalysisParameterError(f"{name} settings require a goal that executes {name}")
            if explicit_preset not in {None, "CUSTOM", *catalog}:
                raise AnalysisParameterError(f"Unknown {name} preset: {explicit_preset}")
            if name in supplied:
                if explicit_preset not in {None, "CUSTOM"}:
                    raise AnalysisParameterError(
                        f"Conflicting {name} settings: choose a named preset or custom parameters"
                    )
                custom = _mapping(supplied[name], name)
                if name == "iqtree":
                    _known_keys(custom, {"model", "sh_alrt", "ufboot", "bnni"}, "iqtree parameters")
                    for key in ("ufboot", "sh_alrt"):
                        if key in custom and not (key == "sh_alrt" and custom[key] is None):
                            _integer(custom[key], f"iqtree.{key}")
                    if "bnni" in custom and type(custom["bnni"]) is not bool:
                        raise AnalysisParameterError("iqtree.bnni must be a boolean")
                    if "model" in custom and not isinstance(custom["model"], str):
                        raise AnalysisParameterError("iqtree.model must be a string")
                    validated = validate_iqtree_custom(**custom)
                else:
                    _known_keys(custom, {"ngen", "nruns", "nchains", "samplefreq", "diagnfreq", "burninfrac"}, "mrbayes parameters")
                    for key, value in custom.items():
                        if key != "burninfrac":
                            _integer(value, f"mrbayes.{key}")
                    if "ngen" not in custom:
                        raise AnalysisParameterError("Custom mrbayes parameters require ngen")
                    burnin = custom.get("burninfrac", 0.25)
                    if type(burnin) not in {int, float} or not math.isfinite(burnin):
                        raise AnalysisParameterError("mrbayes.burninfrac must be a finite number")
                    validated = validate_mrbayes_custom(**{
                        **MRBAYES_PRESETS["TEST"].parameters(), **custom,
                    })
                    if validated.samplefreq > validated.ngen or validated.diagnfreq > validated.ngen:
                        raise AnalysisParameterError("MrBayes samplefreq and diagnfreq cannot exceed ngen")
                supplied[name] = preset_to_dict(validated)
                selected[name] = "CUSTOM"
            elif explicit_preset == "CUSTOM":
                raise AnalysisParameterError(f"CUSTOM {name} preset requires custom parameters")
            else:
                selected[name] = explicit_preset or "TEST"
        resource = resource_preset if resource_preset is not None else "AUTO"
        if not isinstance(resource, str):
            raise AnalysisParameterError("resource_preset must be a string")
        resource = resource.strip().upper()
        make_iqtree_resource_setting(resource)
        if resource_preset is not None and not active["iqtree"]:
            raise AnalysisParameterError("IQ-TREE resource settings require a goal that executes IQ-TREE")
        labels = [
            supplied[name]["result_label"] if selected[name] == "CUSTOM"
            else catalog[selected[name]].result_label
            for name, catalog in (("iqtree", IQTREE_PRESETS), ("mrbayes", MRBAYES_PRESETS))
            if active[name]
        ]
        label = next(
            (value for value in ("TEST", "CUSTOM", "EXPLORATORY", "FORMAL_CANDIDATE") if value in labels),
            "PREPARED_DATA",
        )
    elif analysis_type == "coi_barcode":
        _known_keys(supplied, {"coi", "marker_qc", "p_distance", "k2p", "asap", "coi_tree", "bptp"}, "parameter groups")
        if {"iqtree", "mrbayes"} & set(selected):
            raise AnalysisParameterError("COI tree settings belong in parameters.coi_tree, not multilocus presets")
        if resource_preset is not None:
            raise AnalysisParameterError("For a COI tree set parameters.coi_tree.threads instead of resource_preset")
        resource = "AUTO"
        label = "EXPLORATORY_SINGLE_LOCUS"
        for name in supplied:
            supplied[name] = _mapping(supplied[name], name)
        validate_barcode_settings(supplied, modules)
    else:
        raise AnalysisParameterError(f"Unsupported analysis type: {analysis_type}")

    if "coi" in supplied:
        coi = _mapping(supplied["coi"], "coi")
        _known_keys(coi, {"genetic_code", "reading_frame", "policy"}, "coi parameters")
        for name in ("genetic_code", "reading_frame"):
            if name in coi:
                _integer(coi[name], f"coi.{name}")
        code = coi.get("genetic_code")
        frame = coi.get("reading_frame", 1)
        if code is not None and code not in SUPPORTED_GENETIC_CODES:
            raise AnalysisParameterError(f"Unsupported NCBI genetic code {code}; choose {SUPPORTED_GENETIC_CODES}")
        if frame not in {1, 2, 3}:
            raise AnalysisParameterError("coi.reading_frame must be 1, 2 or 3")
        if "policy" in coi and not isinstance(coi["policy"], str):
            raise AnalysisParameterError("coi.policy must be a string")
        supplied["coi"] = {
            "reading_frame": frame,
            "policy": "Researcher-selected COI settings; validate against the study organism",
            **coi,
        }
    if "marker_qc" in supplied:
        qc = _mapping(supplied["marker_qc"], "marker_qc")
        _known_keys(qc, {"require_unique_frame", "automatic_exclusion"}, "marker_qc parameters")
        if any(type(value) is not bool for value in qc.values()):
            raise AnalysisParameterError("marker_qc settings must be booleans")
        if qc.get("automatic_exclusion", False):
            raise AnalysisParameterError("Automatic marker QC exclusion is not implemented")
        supplied["marker_qc"] = {"require_unique_frame": True, "automatic_exclusion": False, **qc}
    return PreparedAnalysisParameters(supplied, selected, resource, label)

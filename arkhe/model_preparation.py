"""Explicit IQ-TREE-to-MrBayes model preparation records."""

from __future__ import annotations

import re
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping


class ModelPreparationError(ValueError):
    pass


@dataclass(frozen=True)
class MrBayesModelMapping:
    partition: str
    modelfinder_model: str
    nst: int
    rates: str
    statefreq: str
    pinvar: bool
    shape: bool
    exactly_equivalent: bool
    approximation_warning: str

    @property
    def lset_command(self) -> str:
        return f"lset applyto=({self.partition}) nst={self.nst} rates={self.rates};"

    @property
    def prset_command(self) -> str:
        return f"prset applyto=({self.partition}) statefreqpr={self.statefreq};"


BASE_MODELS: Mapping[str, tuple[int, str]] = {
    "JC": (1, "fixed(equal)"),
    "JC69": (1, "fixed(equal)"),
    "F81": (1, "dirichlet(1,1,1,1)"),
    "K2P": (2, "fixed(equal)"),
    "K80": (2, "fixed(equal)"),
    "HKY": (2, "dirichlet(1,1,1,1)"),
    "HKY85": (2, "dirichlet(1,1,1,1)"),
    "SYM": (6, "fixed(equal)"),
    "GTR": (6, "dirichlet(1,1,1,1)"),
}


def mrbayes_model_selection_command(
    partition_file: str | Path,
    *,
    alignment_file: str | Path | None = None,
    threads: int | str,
    max_threads: int | None = None,
    seed: int,
    prefix: str | Path,
) -> tuple[str, ...]:
    if isinstance(threads, int) and threads < 1:
        raise ValueError("threads must be positive")
    if isinstance(threads, str) and threads != "AUTO":
        raise ValueError("threads string must be AUTO")
    command = [
        "iqtree3",
    ]
    if alignment_file is not None:
        command.extend(("-s", str(alignment_file), "-st", "DNA"))
    command.extend((
        "-p", str(partition_file),
        "-m",
        "MF",
        "-mset",
        "mrbayes",
        "-T",
        str(threads),
        "--seed",
        str(seed),
        "--prefix",
        str(prefix),
    ))
    if max_threads is not None:
        if max_threads < 1:
            raise ValueError("max_threads must be positive")
        command.extend(("-ntmax", str(max_threads)))
    return tuple(command)


def parse_mrbayes_scheme_nexus(
    nexus_path: str | Path,
    partition_names: tuple[str, ...],
) -> dict[str, str]:
    """Parse IQ-TREE ``-mset mrbayes`` lset commands without guessing models."""
    path = Path(nexus_path).expanduser().resolve()
    text = path.read_text(encoding="utf-8", errors="replace")
    commands: dict[int, str] = {}
    for match in re.finditer(
        r"(?is)\blset\s+applyto\s*=\s*\(\s*(\d+)\s*\)\s+([^;]+);",
        text,
    ):
        index = int(match.group(1))
        arguments = " ".join(match.group(2).split())
        if index in commands and commands[index] != arguments:
            raise ModelPreparationError(f"Conflicting lset commands for partition {index}")
        commands[index] = arguments
    expected = set(range(1, len(partition_names) + 1))
    if set(commands) != expected:
        missing = sorted(expected - set(commands))
        extra = sorted(set(commands) - expected)
        raise ModelPreparationError(
            f"IQ-TREE MrBayes scheme partition mismatch; missing={missing}, extra={extra}"
        )
    return {name: commands[index] for index, name in enumerate(partition_names, start=1)}


def write_model_preparation_record(
    output_path: str | Path,
    models: Mapping[str, str],
    *,
    command: tuple[str, ...],
    source_nexus: str | Path,
) -> Path:
    path = Path(output_path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "selection_mode": "IQ-TREE ModelFinder -mset mrbayes",
                "command": list(command),
                "source_nexus": str(Path(source_nexus).expanduser().resolve()),
                "partition_models": dict(models),
                "silent_default_used": False,
            },
            ensure_ascii=False,
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return path


def map_model_to_mrbayes(
    partition: str,
    modelfinder_model: str,
) -> MrBayesModelMapping:
    model = modelfinder_model.strip().upper()
    base = model.split("+", 1)[0]
    if base not in BASE_MODELS:
        raise ModelPreparationError(
            f"Model {modelfinder_model!r} cannot be expressed exactly by the tested MrBayes map"
        )
    nst, statefreq = BASE_MODELS[base]
    has_i = bool(re.search(r"(?:^|\+)I(?:\+|$)", model))
    has_g = bool(re.search(r"(?:^|\+)G(?:\d+)?(?:\+|$)", model))
    if has_i and has_g:
        rates = "invgamma"
    elif has_i:
        rates = "propinv"
    elif has_g:
        rates = "gamma"
    else:
        rates = "equal"
    frequency_tokens = [token for token in model.split("+")[1:] if token.startswith("F")]
    warning = ""
    equivalent = True
    if frequency_tokens:
        warning = (
            f"IQ-TREE frequency modifier +{frequency_tokens[0]} is not copied as a fixed vector; "
            "MrBayes uses the explicitly recorded statefreq prior"
        )
        equivalent = False
    unsupported = [
        token
        for token in model.split("+")[1:]
        if not token.startswith("F")
        and token != "I"
        and not re.fullmatch(r"G\d*", token)
    ]
    if unsupported:
        raise ModelPreparationError(
            f"Unsupported MrBayes rate modifier(s): {', '.join(unsupported)}"
        )
    return MrBayesModelMapping(
        partition=partition,
        modelfinder_model=modelfinder_model,
        nst=nst,
        rates=rates,
        statefreq=statefreq,
        pinvar=has_i,
        shape=has_g,
        exactly_equivalent=equivalent,
        approximation_warning=warning,
    )


def prepare_partition_models(
    models: Mapping[str, str],
) -> tuple[MrBayesModelMapping, ...]:
    if not models:
        raise ModelPreparationError("No per-partition models were provided")
    return tuple(
        map_model_to_mrbayes(str(index), model)
        for index, (_partition_name, model) in enumerate(models.items(), start=1)
    )

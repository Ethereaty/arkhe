"""Transparent nucleotide distances for aligned barcode sequences.

Both implementations use pairwise deletion for columns containing anything
other than A, C, G, or T.  This policy is intentionally recorded in every
machine-readable output instead of being hidden inside a third-party library.
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable

from .marker_qc import MarkerSequence


TRANSITIONS = frozenset({("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})


@dataclass(frozen=True)
class PDistancePair:
    first: str
    second: str
    comparable_sites: int
    differences: int
    distance: float | None
    status: str


@dataclass(frozen=True)
class PDistanceResult:
    identifiers: tuple[str, ...]
    pairs: tuple[PDistancePair, ...]
    missing_policy: str = "pairwise_deletion_non_acgt"

    def distance(self, first: str, second: str) -> float | None:
        if first == second:
            return 0.0
        for pair in self.pairs:
            if {pair.first, pair.second} == {first, second}:
                return pair.distance
        raise KeyError((first, second))


@dataclass(frozen=True)
class K2PPair:
    first: str
    second: str
    comparable_sites: int
    transitions: int
    transversions: int
    p: float | None
    q: float | None
    distance: float | None
    status: str


@dataclass(frozen=True)
class K2PResult:
    identifiers: tuple[str, ...]
    pairs: tuple[K2PPair, ...]
    missing_policy: str = "pairwise_deletion_non_acgt"

    def distance(self, first: str, second: str) -> float | None:
        if first == second:
            return 0.0
        for pair in self.pairs:
            if {pair.first, pair.second} == {first, second}:
                return pair.distance
        raise KeyError((first, second))


def _validated_alignment(
    records: Iterable[MarkerSequence],
    *,
    method: str,
) -> tuple[MarkerSequence, ...]:
    values = tuple(records)
    if len(values) < 2:
        raise ValueError(f"{method} requires at least two aligned sequences")
    identifiers = [record.identifier for record in values]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError(f"{method} identifiers must be unique")
    lengths = {len(record.sequence) for record in values}
    if len(lengths) != 1:
        raise ValueError(f"{method} input sequences must be aligned and equal length")
    return values


def calculate_p_distance(records: Iterable[MarkerSequence]) -> PDistanceResult:
    """Calculate uncorrected p-distance with explicit pairwise deletion."""
    values = _validated_alignment(records, method="p-distance")
    pairs: list[PDistancePair] = []
    for left_index, left in enumerate(values):
        for right in values[left_index + 1 :]:
            comparable = differences = 0
            for first, second in zip(left.sequence.upper(), right.sequence.upper()):
                if first not in "ACGT" or second not in "ACGT":
                    continue
                comparable += 1
                differences += first != second
            if comparable == 0:
                pairs.append(
                    PDistancePair(
                        left.identifier,
                        right.identifier,
                        0,
                        0,
                        None,
                        "NO_COMPARABLE_SITES",
                    )
                )
                continue
            pairs.append(
                PDistancePair(
                    left.identifier,
                    right.identifier,
                    comparable,
                    differences,
                    differences / comparable,
                    "OK",
                )
            )
    return PDistanceResult(
        tuple(record.identifier for record in values),
        tuple(pairs),
    )


def calculate_k2p(records: Iterable[MarkerSequence]) -> K2PResult:
    """Calculate K80/K2P with explicit pairwise deletion and domain checks."""
    values = _validated_alignment(records, method="K2P")
    identifiers = [record.identifier for record in values]
    pairs: list[K2PPair] = []
    for left_index, left in enumerate(values):
        for right in values[left_index + 1 :]:
            comparable = transitions = transversions = 0
            for first, second in zip(left.sequence.upper(), right.sequence.upper()):
                if first not in "ACGT" or second not in "ACGT":
                    continue
                comparable += 1
                if first == second:
                    continue
                if (first, second) in TRANSITIONS:
                    transitions += 1
                else:
                    transversions += 1
            if comparable == 0:
                pairs.append(
                    K2PPair(
                        left.identifier, right.identifier, 0, 0, 0,
                        None, None, None, "NO_COMPARABLE_SITES",
                    )
                )
                continue
            p = transitions / comparable
            q = transversions / comparable
            first_domain = 1 - 2 * p - q
            second_domain = 1 - 2 * q
            if first_domain <= 0 or second_domain <= 0:
                distance = None
                status = "SATURATED_OR_OUTSIDE_K2P_DOMAIN"
            else:
                distance = -0.5 * math.log(first_domain) - 0.25 * math.log(second_domain)
                status = "OK"
            pairs.append(
                K2PPair(
                    left.identifier, right.identifier, comparable, transitions,
                    transversions, p, q, distance, status,
                )
            )
    return K2PResult(tuple(identifiers), tuple(pairs))


def write_p_distance_outputs(
    result: PDistanceResult,
    output_dir: str | Path,
) -> tuple[Path, Path, Path]:
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    matrix_path = destination / "p_distance_matrix.tsv"
    pairs_path = destination / "p_distance_pairs.tsv"
    summary_path = destination / "p_distance_summary.json"
    distance_by_pair = {
        (pair.first, pair.second): pair.distance for pair in result.pairs
    }
    distance_by_pair.update(
        {(second, first): distance for (first, second), distance in tuple(distance_by_pair.items())}
    )
    with matrix_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("taxon_id", *result.identifiers))
        for first in result.identifiers:
            writer.writerow(
                (
                    first,
                    *(
                        "0.0000000000"
                        if first == second
                        else "NA"
                        if distance_by_pair[(first, second)] is None
                        else f"{distance_by_pair[(first, second)]:.10f}"
                        for second in result.identifiers
                    ),
                )
            )
    with pairs_path.open("w", encoding="utf-8", newline="") as handle:
        fields = tuple(PDistancePair.__dataclass_fields__)
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(asdict(pair) for pair in result.pairs)
    finite = [pair.distance for pair in result.pairs if pair.distance is not None]
    summary = {
        "schema_version": 1,
        "method": "uncorrected p-distance",
        "missing_policy": result.missing_policy,
        "sequence_count": len(result.identifiers),
        "pair_count": len(result.pairs),
        "finite_pair_count": len(finite),
        "undefined_pair_count": len(result.pairs) - len(finite),
        "minimum": min(finite) if finite else None,
        "maximum": max(finite) if finite else None,
        "mean": sum(finite) / len(finite) if finite else None,
    }
    summary_path.write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return matrix_path, pairs_path, summary_path


def write_k2p_outputs(
    result: K2PResult,
    output_dir: str | Path,
) -> tuple[Path, Path, Path]:
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    matrix_path = destination / "k2p_matrix.tsv"
    pairs_path = destination / "k2p_pairs.tsv"
    summary_path = destination / "k2p_summary.json"
    distance_by_pair = {
        (pair.first, pair.second): pair.distance for pair in result.pairs
    }
    distance_by_pair.update(
        {(second, first): distance for (first, second), distance in tuple(distance_by_pair.items())}
    )
    with matrix_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("taxon_id", *result.identifiers))
        for first in result.identifiers:
            writer.writerow(
                (
                    first,
                    *(
                        "0.0000000000"
                        if first == second
                        else "NA"
                        if distance_by_pair[(first, second)] is None
                        else f"{distance_by_pair[(first, second)]:.10f}"
                        for second in result.identifiers
                    ),
                )
            )
    with pairs_path.open("w", encoding="utf-8", newline="") as handle:
        fields = tuple(K2PPair.__dataclass_fields__)
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(asdict(pair) for pair in result.pairs)
    finite = [pair.distance for pair in result.pairs if pair.distance is not None]
    summary = {
        "schema_version": 1,
        "method": "Kimura two-parameter (K80/K2P)",
        "missing_policy": result.missing_policy,
        "sequence_count": len(result.identifiers),
        "pair_count": len(result.pairs),
        "finite_pair_count": len(finite),
        "undefined_pair_count": len(result.pairs) - len(finite),
        "minimum": min(finite) if finite else None,
        "maximum": max(finite) if finite else None,
        "mean": sum(finite) / len(finite) if finite else None,
    }
    summary_path.write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return matrix_path, pairs_path, summary_path

"""Human-in-the-loop Xia substitution-saturation record and interpretation."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from enum import Enum
from pathlib import Path
from typing import Mapping

from .project import now_iso, write_json_atomic


class SaturationError(ValueError):
    pass


class SaturationState(str, Enum):
    NOT_SATURATED = "NOT_SATURATED"
    SATURATION_RISK = "SATURATION_RISK"
    UNCERTAIN = "UNCERTAIN"


class SaturationRecommendation(str, Enum):
    USE_COI123 = "USE_COI123"
    CONSIDER_COI12 = "CONSIDER_COI12"
    BOTH_OR_MANUAL_REVIEW = "BOTH_OR_MANUAL_REVIEW"


class DatasetDecision(str, Enum):
    COI123 = "COI123"
    COI12 = "COI12"
    BOTH = "BOTH"
    STOP = "STOP"


@dataclass(frozen=True)
class SaturationMeasurement:
    dataset: str
    sequence_count: int
    iss: float
    iss_c_sym: float
    p_sym: float
    iss_c_asym: float
    p_asym: float

    def __post_init__(self) -> None:
        if self.dataset not in {"COI123", "COI12", "COI3"}:
            raise SaturationError(f"Unknown saturation dataset: {self.dataset}")
        if self.sequence_count < 1:
            raise SaturationError("sequence_count must be positive")
        for name, value in (
            ("iss", self.iss),
            ("iss_c_sym", self.iss_c_sym),
            ("iss_c_asym", self.iss_c_asym),
        ):
            if value < 0:
                raise SaturationError(f"{name} cannot be negative")
        for name, value in (("p_sym", self.p_sym), ("p_asym", self.p_asym)):
            if not 0 <= value <= 1:
                raise SaturationError(f"{name} must be between 0 and 1")


@dataclass(frozen=True)
class SaturationInterpretation:
    states: Mapping[str, SaturationState]
    recommendation: SaturationRecommendation
    reasons: tuple[str, ...]


@dataclass(frozen=True)
class SaturationRecord:
    measurements: tuple[SaturationMeasurement, ...]
    interpretation: SaturationInterpretation
    user_decision: DatasetDecision
    dambe_version: str
    source_report: str
    recorded_at: str


def classify_measurement(value: SaturationMeasurement) -> SaturationState:
    if value.sequence_count < 4:
        return SaturationState.UNCERTAIN
    sym_clear = value.iss < value.iss_c_sym and value.p_sym < 0.05
    asym_clear = value.iss < value.iss_c_asym and value.p_asym < 0.05
    sym_risk = value.iss >= value.iss_c_sym or value.p_sym >= 0.05
    asym_risk = value.iss >= value.iss_c_asym or value.p_asym >= 0.05
    if sym_clear and asym_clear:
        return SaturationState.NOT_SATURATED
    if sym_risk and asym_risk:
        return SaturationState.SATURATION_RISK
    return SaturationState.UNCERTAIN


def interpret_saturation(
    measurements: tuple[SaturationMeasurement, ...],
) -> SaturationInterpretation:
    values = {measurement.dataset: measurement for measurement in measurements}
    missing = {"COI123", "COI12", "COI3"} - set(values)
    if missing:
        raise SaturationError("Missing saturation measurements: " + ", ".join(sorted(missing)))
    states = {name: classify_measurement(value) for name, value in values.items()}
    reasons: list[str] = []
    if states["COI3"] is SaturationState.NOT_SATURATED:
        recommendation = SaturationRecommendation.USE_COI123
        reasons.append("COI3 Iss is significantly below both applicable critical values")
    elif (
        states["COI3"] is SaturationState.SATURATION_RISK
        and states["COI12"] is SaturationState.NOT_SATURATED
    ):
        recommendation = SaturationRecommendation.CONSIDER_COI12
        reasons.append("COI3 shows saturation risk while COI12 does not")
    else:
        recommendation = SaturationRecommendation.BOTH_OR_MANUAL_REVIEW
        reasons.append("Symmetric/asymmetric conclusions conflict or the result is otherwise uncertain")
    reasons.append("This is advisory; ARKHE never removes COI3 automatically")
    return SaturationInterpretation(states, recommendation, tuple(reasons))


def make_saturation_record(
    measurements: tuple[SaturationMeasurement, ...],
    decision: DatasetDecision,
    *,
    dambe_version: str = "",
    source_report: str = "",
) -> SaturationRecord:
    interpretation = interpret_saturation(measurements)
    return SaturationRecord(
        measurements=measurements,
        interpretation=interpretation,
        user_decision=decision,
        dambe_version=dambe_version,
        source_report=source_report,
        recorded_at=now_iso(),
    )


def prepared_dataset_labels(decision: DatasetDecision) -> tuple[str, ...]:
    if decision is DatasetDecision.COI123:
        return ("COI123",)
    if decision is DatasetDecision.COI12:
        return ("COI12",)
    if decision is DatasetDecision.BOTH:
        return ("COI123", "COI12")
    return ()


def write_saturation_outputs(
    record: SaturationRecord,
    output_dir: str | Path,
) -> tuple[Path, Path, Path]:
    destination = Path(output_dir).expanduser().resolve()
    destination.mkdir(parents=True, exist_ok=True)
    document = {
        "schema_version": 1,
        "recorded_at": record.recorded_at,
        "dambe_version": record.dambe_version,
        "source_report": record.source_report,
        "measurements": [asdict(value) for value in record.measurements],
        "states": {
            name: state.value for name, state in record.interpretation.states.items()
        },
        "recommendation": record.interpretation.recommendation.value,
        "reasons": list(record.interpretation.reasons),
        "user_decision": record.user_decision.value,
        "prepared_dataset_labels": list(prepared_dataset_labels(record.user_decision)),
        "automatic_third_position_deletion": False,
    }
    json_path = write_json_atomic(destination / "saturation_record.json", document)
    tsv_path = destination / "saturation_record.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = (
            "dataset", "sequence_count", "iss", "iss_c_sym", "p_sym",
            "iss_c_asym", "p_asym", "state",
        )
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for value in record.measurements:
            row = asdict(value)
            row["state"] = record.interpretation.states[value.dataset].value
            writer.writerow(row)
    markdown = destination / "saturation_interpretation.md"
    lines = [
        "# COI substitution-saturation interpretation",
        "",
        f"Recommendation: {record.interpretation.recommendation.value}",
        f"User decision: {record.user_decision.value}",
        "",
        "ARKHE did not automatically delete any third-codon positions.",
        "",
        "## Reasons",
        "",
        *(f"- {reason}" for reason in record.interpretation.reasons),
    ]
    markdown.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return json_path, tsv_path, markdown

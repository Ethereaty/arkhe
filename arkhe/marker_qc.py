"""Marker-level sequence QC with a COI protein-coding policy."""

from __future__ import annotations

import csv
import json
import statistics
from dataclasses import asdict, dataclass
from enum import Enum
from pathlib import Path
from typing import Iterable

from .coi import genetic_code_table, translate_codon


IUPAC_DNA = frozenset("ACGTURYSWKMBDHVN?-")


class QCStatus(str, Enum):
    PASS = "PASS"
    WARN = "WARN"
    FAIL = "FAIL"


@dataclass(frozen=True)
class MarkerSequence:
    identifier: str
    sequence: str


@dataclass(frozen=True)
class QCIssue:
    severity: QCStatus
    code: str
    message: str


@dataclass(frozen=True)
class SequenceQC:
    identifier: str
    status: QCStatus
    length: int
    gc_fraction: float | None
    ambiguous_bases: int
    selected_frame: int | None
    stop_free_frames: tuple[int, ...]
    translation: str
    issues: tuple[QCIssue, ...]

    def to_dict(self) -> dict[str, object]:
        value = asdict(self)
        value["status"] = self.status.value
        value["issues"] = [
            {**asdict(issue), "severity": issue.severity.value}
            for issue in self.issues
        ]
        return value


@dataclass(frozen=True)
class MarkerQCPolicy:
    marker_name: str
    protein_coding: bool = False
    genetic_code: int | None = None
    preferred_frame: int | None = None
    require_unique_frame: bool = True
    min_length: int | None = None
    max_length: int | None = None
    relative_length_warning: float = 0.20
    minimum_length_delta: int = 30

    def __post_init__(self) -> None:
        if self.protein_coding and self.genetic_code is None:
            raise ValueError("Protein-coding marker QC requires an explicit genetic code")
        if self.preferred_frame not in {None, 1, 2, 3}:
            raise ValueError("preferred_frame must be 1, 2, 3, or None")
        if not 0 <= self.relative_length_warning <= 1:
            raise ValueError("relative_length_warning must be between 0 and 1")


@dataclass(frozen=True)
class MarkerQCResult:
    marker_name: str
    status: QCStatus
    policy: MarkerQCPolicy
    records: tuple[SequenceQC, ...]
    median_length: float | None

    @property
    def pass_count(self) -> int:
        return sum(record.status is QCStatus.PASS for record in self.records)

    @property
    def warn_count(self) -> int:
        return sum(record.status is QCStatus.WARN for record in self.records)

    @property
    def fail_count(self) -> int:
        return sum(record.status is QCStatus.FAIL for record in self.records)

    def to_dict(self) -> dict[str, object]:
        return {
            "schema_version": 1,
            "marker": self.marker_name,
            "status": self.status.value,
            "policy": asdict(self.policy),
            "median_length": self.median_length,
            "counts": {
                "records": len(self.records),
                "pass": self.pass_count,
                "warn": self.warn_count,
                "fail": self.fail_count,
            },
            "records": [record.to_dict() for record in self.records],
            "scientific_scope": (
                "Sequence eligibility and coding continuity only; this report "
                "does not establish species identity or taxonomic status. "
                "A raw sequence without a continuous stop-free ORF is labelled "
                "as suspected frame disruption; confirming a specific internal "
                "frameshift requires a trusted reference or codon alignment."
            ),
        }


def read_fasta(path: str | Path) -> tuple[MarkerSequence, ...]:
    """Read a FASTA file without changing identifiers or sequence content."""
    source = Path(path)
    records: list[MarkerSequence] = []
    identifier: str | None = None
    sequence: list[str] = []
    for raw in source.read_text(encoding="utf-8-sig").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                records.append(MarkerSequence(identifier, "".join(sequence).upper()))
            identifier = line[1:].strip()
            sequence = []
        elif identifier is None:
            raise ValueError("Sequence text appears before the first FASTA header")
        else:
            sequence.append(line)
    if identifier is not None:
        records.append(MarkerSequence(identifier, "".join(sequence).upper()))
    if not records:
        raise ValueError("No FASTA records found")
    return tuple(records)


def write_fasta(records: Iterable[MarkerSequence], path: str | Path) -> Path:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        "".join(f">{record.identifier}\n{record.sequence}\n" for record in records),
        encoding="utf-8",
    )
    return destination


def _coding_frames(sequence: str, genetic_code: int) -> dict[int, tuple[str, tuple[int, ...]]]:
    table = genetic_code_table(genetic_code)
    result: dict[int, tuple[str, tuple[int, ...]]] = {}
    for frame in (1, 2, 3):
        available = sequence[frame - 1 :]
        coding = available[: len(available) - len(available) % 3]
        translation = "".join(
            translate_codon(coding[index : index + 3], table)
            for index in range(0, len(coding), 3)
        )
        informative = [index for index, aa in enumerate(translation) if aa != "X"]
        terminal = informative[-1] if informative else -1
        stops = tuple(
            index + 1
            for index, aa in enumerate(translation)
            if aa == "*" and index != terminal
        )
        result[frame] = (translation, stops)
    return result


def assess_marker(
    records: Iterable[MarkerSequence],
    policy: MarkerQCPolicy,
) -> MarkerQCResult:
    """Assess every sequence and retain failures instead of filtering them."""
    values = tuple(records)
    if not values:
        raise ValueError("Marker QC requires at least one sequence")
    lengths = [len(record.sequence) for record in values]
    median = statistics.median(lengths)
    duplicate_ids = {
        identifier
        for identifier in (record.identifier for record in values)
        if sum(item.identifier == identifier for item in values) > 1
    }
    assessed: list[SequenceQC] = []
    for record in values:
        sequence = record.sequence.upper().replace("U", "T")
        issues: list[QCIssue] = []
        illegal = sorted(set(sequence) - IUPAC_DNA)
        if not record.identifier:
            issues.append(QCIssue(QCStatus.FAIL, "EMPTY_ID", "FASTA identifier is empty"))
        if record.identifier in duplicate_ids:
            issues.append(QCIssue(QCStatus.FAIL, "DUPLICATE_ID", "FASTA identifier is duplicated"))
        if not sequence:
            issues.append(QCIssue(QCStatus.FAIL, "EMPTY_SEQUENCE", "Sequence is empty"))
        if illegal:
            issues.append(
                QCIssue(QCStatus.FAIL, "ILLEGAL_CHARACTERS", "".join(illegal))
            )
        canonical = sum(base in "ACGT" for base in sequence)
        gc = (
            sum(base in "GC" for base in sequence) / canonical
            if canonical
            else None
        )
        ambiguous = sum(base not in "ACGT" for base in sequence)
        if ambiguous:
            issues.append(
                QCIssue(
                    QCStatus.WARN,
                    "AMBIGUOUS_BASES",
                    f"{ambiguous} non-ACGT symbols are present",
                )
            )
        if policy.min_length is not None and len(sequence) < policy.min_length:
            issues.append(QCIssue(QCStatus.WARN, "SHORT_SEQUENCE", f"length {len(sequence)}"))
        if policy.max_length is not None and len(sequence) > policy.max_length:
            issues.append(QCIssue(QCStatus.WARN, "LONG_SEQUENCE", f"length {len(sequence)}"))
        delta = abs(len(sequence) - median)
        if (
            median
            and delta >= policy.minimum_length_delta
            and delta / median > policy.relative_length_warning
        ):
            issues.append(
                QCIssue(
                    QCStatus.WARN,
                    "DATASET_LENGTH_OUTLIER",
                    f"length {len(sequence)} versus dataset median {median:g}",
                )
            )
        selected_frame: int | None = None
        stop_free: tuple[int, ...] = ()
        translation = ""
        if policy.protein_coding and not illegal and sequence:
            if "-" in sequence:
                issues.append(
                    QCIssue(
                        QCStatus.FAIL,
                        "GAP_IN_RAW_CODING_SEQUENCE",
                        "Raw coding sequence contains gap characters",
                    )
                )
                frames = {}
            else:
                frames = _coding_frames(sequence, int(policy.genetic_code))
            stop_free = tuple(frame for frame, (_aa, stops) in frames.items() if not stops)
            if not stop_free:
                issues.append(
                    QCIssue(
                        QCStatus.FAIL,
                        "FRAME_DISRUPTION_SUSPECTED",
                        "Every forward reading frame contains an internal stop codon; "
                        "possible frameshift, pseudogene/NUMT, sequencing error, or "
                        "incorrect genetic-code/orientation configuration",
                    )
                )
            elif policy.require_unique_frame and len(stop_free) != 1:
                issues.append(
                    QCIssue(
                        QCStatus.FAIL,
                        "AMBIGUOUS_ORF",
                        "Stop-free forward frames: " + ",".join(map(str, stop_free)),
                    )
                )
            else:
                selected_frame = (
                    policy.preferred_frame
                    if policy.preferred_frame in stop_free
                    else stop_free[0]
                )
                translation = frames[selected_frame][0]
                if (
                    policy.preferred_frame is not None
                    and selected_frame != policy.preferred_frame
                ):
                    issues.append(
                        QCIssue(
                            QCStatus.WARN,
                            "FRAME_OFFSET_DIFFERS",
                            f"selected frame {selected_frame}; configured preference "
                            f"was {policy.preferred_frame}",
                        )
                    )
                if len(stop_free) > 1:
                    issues.append(
                        QCIssue(
                            QCStatus.WARN,
                            "AMBIGUOUS_ORF",
                            "Stop-free forward frames: " + ",".join(map(str, stop_free)),
                        )
                    )
                coding_length = len(sequence) - (selected_frame - 1)
                if coding_length % 3:
                    issues.append(
                        QCIssue(
                            QCStatus.WARN,
                            "PARTIAL_TERMINAL_CODON",
                            f"{coding_length % 3} trailing base(s) lie outside complete codons",
                        )
                    )
        status = (
            QCStatus.FAIL
            if any(issue.severity is QCStatus.FAIL for issue in issues)
            else QCStatus.WARN
            if issues
            else QCStatus.PASS
        )
        assessed.append(
            SequenceQC(
                record.identifier,
                status,
                len(sequence),
                gc,
                ambiguous,
                selected_frame,
                stop_free,
                translation,
                tuple(issues),
            )
        )
    overall = (
        QCStatus.FAIL
        if any(record.status is QCStatus.FAIL for record in assessed)
        else QCStatus.WARN
        if any(record.status is QCStatus.WARN for record in assessed)
        else QCStatus.PASS
    )
    return MarkerQCResult(policy.marker_name, overall, policy, tuple(assessed), median)


def write_qc_outputs(
    result: MarkerQCResult,
    output_dir: str | Path,
) -> tuple[Path, Path]:
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    json_path = destination / "marker_qc.json"
    tsv_path = destination / "marker_qc.tsv"
    json_path.write_text(
        json.dumps(result.to_dict(), ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        fields = (
            "identifier", "status", "length", "gc_fraction", "ambiguous_bases",
            "selected_frame", "stop_free_frames", "issue_codes", "issue_messages",
        )
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for record in result.records:
            writer.writerow(
                {
                    "identifier": record.identifier,
                    "status": record.status.value,
                    "length": record.length,
                    "gc_fraction": "" if record.gc_fraction is None else f"{record.gc_fraction:.6f}",
                    "ambiguous_bases": record.ambiguous_bases,
                    "selected_frame": record.selected_frame or "",
                    "stop_free_frames": ",".join(map(str, record.stop_free_frames)),
                    "issue_codes": ";".join(issue.code for issue in record.issues),
                    "issue_messages": "; ".join(issue.message for issue in record.issues),
                }
            )
    return json_path, tsv_path

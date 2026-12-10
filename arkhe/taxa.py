"""Project-level taxon metadata and deterministic multi-gene auditing."""

from __future__ import annotations

import csv
import io
import os
import re
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Literal, Mapping, Sequence


TAXA_SCHEMA_VERSION = 1
TAXON_GENE_MATRIX_SCHEMA_VERSION = 1
TAXON_VALIDATION_REPORT_SCHEMA_VERSION = 1
TAXA_FILE_NAME = "taxa.tsv"
TAXA_FIELDNAMES = (
    "schema_version",
    "taxon_id",
    "display_name",
    "role",
    "focal",
    "notes",
)
ALLOWED_ROLES = frozenset({"ingroup", "outgroup", "unassigned"})
ALLOWED_FOCAL_VALUES = frozenset({"yes", "no"})
EXPECTED_FOUR_GENE_NAMES = ("COI", "16S", "18S", "28S")
STABLE_TAXON_ID_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
USABLE_DNA_SYMBOLS = frozenset("ACGTURYKMSWBDHV")


class TaxaError(RuntimeError):
    """Base exception for taxon metadata failures."""


class TaxaSchemaError(TaxaError):
    """Raised when a taxa TSV does not match the supported schema."""


class TaxaValidationError(TaxaError):
    """Raised when a metadata value is invalid and cannot be interpreted."""


@dataclass(frozen=True)
class TaxonAuditIssue:
    severity: Literal["error", "warning", "info"]
    code: str
    message: str
    taxon_id: str = ""
    gene_name: str = ""
    related_taxon_id: str = ""

    def to_row(self) -> dict[str, str | int]:
        return {
            "schema_version": TAXON_VALIDATION_REPORT_SCHEMA_VERSION,
            "severity": self.severity,
            "code": self.code,
            "taxon_id": self.taxon_id,
            "gene_name": self.gene_name,
            "related_taxon_id": self.related_taxon_id,
            "message": self.message,
        }


@dataclass(frozen=True)
class TaxonRecord:
    taxon_id: str
    display_name: str
    role: Literal["ingroup", "outgroup", "unassigned"]
    focal: Literal["yes", "no"]
    notes: str = ""
    schema_version: int = TAXA_SCHEMA_VERSION

    def __post_init__(self) -> None:
        if self.schema_version != TAXA_SCHEMA_VERSION:
            raise TaxaSchemaError(
                f"Unsupported taxa.tsv schema_version: {self.schema_version}"
            )
        if not STABLE_TAXON_ID_RE.fullmatch(self.taxon_id):
            raise TaxaValidationError(
                "taxon_id must start with an ASCII letter and contain only "
                f"ASCII letters, numbers, and underscores: {self.taxon_id!r}"
            )
        if not self.display_name.strip():
            raise TaxaValidationError(
                f"display_name cannot be empty for taxon_id {self.taxon_id!r}"
            )
        if self.role not in ALLOWED_ROLES:
            raise TaxaValidationError(
                f"Invalid role {self.role!r} for {self.taxon_id}; "
                f"allowed values: {', '.join(sorted(ALLOWED_ROLES))}"
            )
        if self.focal not in ALLOWED_FOCAL_VALUES:
            raise TaxaValidationError(
                f"Invalid focal value {self.focal!r} for {self.taxon_id}; "
                "allowed values: no, yes"
            )

    def to_row(self) -> dict[str, str | int]:
        return {
            "schema_version": self.schema_version,
            "taxon_id": self.taxon_id,
            "display_name": self.display_name,
            "role": self.role,
            "focal": self.focal,
            "notes": self.notes,
        }


@dataclass(frozen=True)
class TaxaMetadata:
    records: tuple[TaxonRecord, ...]
    definition_issues: tuple[TaxonAuditIssue, ...] = ()

    def __post_init__(self) -> None:
        counts = Counter(record.taxon_id for record in self.records)
        duplicates = sorted(taxon_id for taxon_id, count in counts.items() if count > 1)
        if duplicates:
            raise TaxaValidationError(
                "TaxaMetadata records must have unique taxon_id values: "
                + ", ".join(duplicates)
            )

    @property
    def records_by_id(self) -> dict[str, TaxonRecord]:
        return {record.taxon_id: record for record in self.records}

    @property
    def biological_outgroups(self) -> tuple[str, ...]:
        return tuple(record.taxon_id for record in self.records if record.role == "outgroup")

    @property
    def focal_taxa(self) -> tuple[str, ...]:
        return tuple(record.taxon_id for record in self.records if record.focal == "yes")

    def taxa_for_role(self, role: str) -> tuple[str, ...]:
        if role not in ALLOWED_ROLES:
            raise ValueError(f"Unknown taxon role: {role}")
        return tuple(record.taxon_id for record in self.records if record.role == role)

    @property
    def display_names(self) -> dict[str, str]:
        return {record.taxon_id: record.display_name for record in self.records}


@dataclass(frozen=True)
class GeneTaxonFile:
    gene_name: str
    path: Path


@dataclass(frozen=True)
class FastaTaxonObservation:
    taxon_id: str
    sequence_length: int
    has_usable_sequence: bool


@dataclass(frozen=True)
class FastaTaxonRead:
    observations: tuple[FastaTaxonObservation, ...]
    issues: tuple[TaxonAuditIssue, ...]

    @property
    def taxon_ids(self) -> tuple[str, ...]:
        return tuple(observation.taxon_id for observation in self.observations)

    @property
    def usable_taxon_ids(self) -> tuple[str, ...]:
        return tuple(
            observation.taxon_id
            for observation in self.observations
            if observation.has_usable_sequence
            and STABLE_TAXON_ID_RE.fullmatch(observation.taxon_id)
        )


@dataclass(frozen=True)
class TaxonAuditResult:
    metadata: TaxaMetadata
    gene_names: tuple[str, ...]
    taxa_by_gene: Mapping[str, tuple[str, ...]]
    usable_taxa_by_gene: Mapping[str, tuple[str, ...]]
    taxon_order: tuple[str, ...]
    rooting_reference: tuple[str, ...]
    issues: tuple[TaxonAuditIssue, ...]

    @property
    def passed(self) -> bool:
        return not any(issue.severity == "error" for issue in self.issues)

    @property
    def error_count(self) -> int:
        return sum(issue.severity == "error" for issue in self.issues)

    @property
    def warning_count(self) -> int:
        return sum(issue.severity == "warning" for issue in self.issues)


@dataclass(frozen=True)
class MrBayesOutgroupDecision:
    biological_outgroups: tuple[str, ...]
    rooting_reference: tuple[str, ...]
    command_taxon: str | None
    reason: str

    @property
    def command_outgroup(self) -> tuple[str, ...]:
        return (self.command_taxon,) if self.command_taxon else ()


@dataclass(frozen=True)
class TaxonAuditPaths:
    taxon_gene_matrix: Path
    ingroup_taxa: Path
    outgroup_taxa: Path
    focal_taxa: Path
    unassigned_taxa: Path
    validation_report: Path

    def as_dict(self) -> dict[str, Path]:
        return {
            "taxon_gene_matrix": self.taxon_gene_matrix,
            "ingroup_taxa": self.ingroup_taxa,
            "outgroup_taxa": self.outgroup_taxa,
            "focal_taxa": self.focal_taxa,
            "unassigned_taxa": self.unassigned_taxa,
            "validation_report": self.validation_report,
        }


def _write_text_atomic(path: Path, text: str) -> Path:
    path = Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
    )
    temporary_path = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    except Exception:
        temporary_path.unlink(missing_ok=True)
        raise
    return path


def _write_tsv_atomic(
    path: Path,
    rows: Iterable[Mapping[str, object]],
    fieldnames: Sequence[str],
) -> Path:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer,
        fieldnames=fieldnames,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    writer.writerows(rows)
    return _write_text_atomic(path, buffer.getvalue())


def create_taxa_template(path: str | Path) -> Path:
    """Create a header-only taxa.tsv without overwriting existing metadata."""
    resolved = Path(path).expanduser().resolve()
    if resolved.exists():
        if not resolved.is_file():
            raise TaxaSchemaError(f"Taxon metadata path is not a file: {resolved}")
        return resolved
    return _write_tsv_atomic(resolved, (), TAXA_FIELDNAMES)


def write_taxa_tsv(path: str | Path, records: Iterable[TaxonRecord]) -> Path:
    """Write validated metadata, rejecting duplicate taxon IDs."""
    materialized = tuple(records)
    counts = Counter(record.taxon_id for record in materialized)
    duplicates = sorted(taxon_id for taxon_id, count in counts.items() if count > 1)
    if duplicates:
        raise TaxaValidationError(
            f"Duplicate taxon_id values cannot be written: {', '.join(duplicates)}"
        )
    return _write_tsv_atomic(Path(path), (record.to_row() for record in materialized), TAXA_FIELDNAMES)


def read_taxa_tsv(path: str | Path) -> TaxaMetadata:
    """Read strict project-level taxon metadata and retain duplicate issues."""
    resolved = Path(path).expanduser().resolve()
    if not resolved.is_file():
        raise TaxaSchemaError(f"taxa.tsv was not found: {resolved}")
    try:
        handle = resolved.open("r", encoding="utf-8-sig", newline="")
    except OSError as error:
        raise TaxaSchemaError(f"Could not read taxa.tsv: {resolved}") from error
    with handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = tuple(reader.fieldnames or ())
        missing_fields = [field for field in TAXA_FIELDNAMES if field not in fieldnames]
        if missing_fields:
            raise TaxaSchemaError(
                "taxa.tsv is missing required column(s): " + ", ".join(missing_fields)
            )
        records: list[TaxonRecord] = []
        first_by_id: dict[str, TaxonRecord] = {}
        issues: list[TaxonAuditIssue] = []
        for line_number, row in enumerate(reader, start=2):
            if not any(str(value or "").strip() for value in row.values()):
                continue
            try:
                schema_version = int(str(row.get("schema_version") or "").strip())
            except ValueError as error:
                raise TaxaSchemaError(
                    f"Invalid schema_version at taxa.tsv line {line_number}"
                ) from error
            try:
                record = TaxonRecord(
                    schema_version=schema_version,
                    taxon_id=str(row.get("taxon_id") or ""),
                    display_name=str(row.get("display_name") or "").strip(),
                    role=str(row.get("role") or "").strip(),
                    focal=str(row.get("focal") or "").strip(),
                    notes=str(row.get("notes") or "").strip(),
                )
            except (TaxaSchemaError, TaxaValidationError) as error:
                raise type(error)(f"{error} (taxa.tsv line {line_number})") from error
            previous = first_by_id.get(record.taxon_id)
            if previous is not None:
                conflicting = previous != record
                issues.append(
                    TaxonAuditIssue(
                        severity="error",
                        code=(
                            "conflicting_taxon_id"
                            if conflicting
                            else "duplicate_taxon_id"
                        ),
                        taxon_id=record.taxon_id,
                        message=(
                            f"taxon_id {record.taxon_id} has conflicting metadata rows"
                            if conflicting
                            else f"taxon_id {record.taxon_id} is repeated in taxa.tsv"
                        ),
                    )
                )
                continue
            first_by_id[record.taxon_id] = record
            records.append(record)
    return TaxaMetadata(tuple(records), tuple(issues))


def read_fasta_taxa(path: str | Path, gene_name: str) -> FastaTaxonRead:
    """Read exact FASTA headers without cleaning, splitting, or role inference."""
    resolved = Path(path).expanduser().resolve()
    if not resolved.is_file():
        return FastaTaxonRead(
            (),
            (
                TaxonAuditIssue(
                    "error",
                    "gene_file_missing",
                    f"Configured FASTA file was not found: {resolved}",
                    gene_name=gene_name,
                ),
            ),
        )

    observations: list[FastaTaxonObservation] = []
    issues: list[TaxonAuditIssue] = []
    current_header: str | None = None
    sequence_parts: list[str] = []

    def finish_record() -> None:
        if current_header is None:
            return
        sequence = "".join(sequence_parts)
        observations.append(
            FastaTaxonObservation(
                current_header,
                len(sequence),
                any(character.upper() in USABLE_DNA_SYMBOLS for character in sequence),
            )
        )

    try:
        with resolved.open("r", encoding="utf-8-sig") as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.rstrip("\r\n")
                if not line.strip():
                    continue
                if line.startswith(">"):
                    finish_record()
                    current_header = line[1:]
                    sequence_parts = []
                    continue
                if current_header is None:
                    issues.append(
                        TaxonAuditIssue(
                            "error",
                            "invalid_fasta_structure",
                            f"Sequence occurs before the first FASTA header at line {line_number}",
                            gene_name=gene_name,
                        )
                    )
                    continue
                sequence_parts.append(line.strip())
    except (OSError, UnicodeError) as error:
        return FastaTaxonRead(
            (),
            (
                TaxonAuditIssue(
                    "error",
                    "gene_file_unreadable",
                    f"Could not read configured FASTA file: {resolved}: {error}",
                    gene_name=gene_name,
                ),
            ),
        )
    finish_record()

    if not observations:
        issues.append(
            TaxonAuditIssue(
                "error",
                "gene_has_no_fasta_records",
                f"No FASTA records were found in {resolved}",
                gene_name=gene_name,
            )
        )
        return FastaTaxonRead((), tuple(issues))

    counts = Counter(observation.taxon_id for observation in observations)
    seen_duplicates: set[str] = set()
    for observation in observations:
        taxon_id = observation.taxon_id
        if not STABLE_TAXON_ID_RE.fullmatch(taxon_id):
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "unstable_fasta_taxon_id",
                    "FASTA header must exactly equal a stable taxon_id using only "
                    "ASCII letters, numbers, and underscores",
                    taxon_id=taxon_id,
                    gene_name=gene_name,
                )
            )
        if counts[taxon_id] > 1 and taxon_id not in seen_duplicates:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "duplicate_fasta_taxon_id",
                    f"taxon_id occurs {counts[taxon_id]} times in one gene FASTA",
                    taxon_id=taxon_id,
                    gene_name=gene_name,
                )
            )
            seen_duplicates.add(taxon_id)
        if observation.sequence_length == 0:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "empty_fasta_sequence",
                    "FASTA record has no sequence and is not considered usable",
                    taxon_id=taxon_id,
                    gene_name=gene_name,
                )
            )
        elif not observation.has_usable_sequence:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "missing_only_fasta_sequence",
                    "FASTA record contains only missing/gap symbols and is not considered usable",
                    taxon_id=taxon_id,
                    gene_name=gene_name,
                )
            )
    return FastaTaxonRead(tuple(observations), tuple(issues))


def normalize_rooting_reference(
    value: str | Iterable[str] | None,
) -> tuple[str, ...]:
    """Normalize a single taxon or an explicit outgroup clade to taxon IDs."""
    if value is None:
        return ()
    values = (value,) if isinstance(value, str) else tuple(value)
    normalized: list[str] = []
    seen: set[str] = set()
    for item in values:
        taxon_id = str(item).strip()
        if not taxon_id or taxon_id in seen:
            continue
        normalized.append(taxon_id)
        seen.add(taxon_id)
    return tuple(normalized)


def canonical_taxon_key(value: str) -> str:
    """Return a comparison-only key; never use it to rename or merge taxa."""
    return re.sub(r"[^a-z0-9]", "", value.casefold())


def audit_taxa_files(
    metadata: TaxaMetadata,
    gene_files: Sequence[GeneTaxonFile],
    rooting_reference: str | Iterable[str] | None = None,
    expected_gene_names: Sequence[str] = EXPECTED_FOUR_GENE_NAMES,
) -> TaxonAuditResult:
    """Audit exact taxon IDs across configured FASTA files and metadata."""
    issues = list(metadata.definition_issues)
    gene_names: list[str] = []
    seen_genes: set[str] = set()
    files_by_gene: dict[str, Path] = {}
    for gene_file in gene_files:
        gene_name = gene_file.gene_name.strip()
        if not gene_name:
            issues.append(
                TaxonAuditIssue(
                    "error", "empty_gene_name", "Configured gene name cannot be empty"
                )
            )
            continue
        if gene_name in seen_genes:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "duplicate_gene_name",
                    f"Configured gene name is repeated: {gene_name}",
                    gene_name=gene_name,
                )
            )
            continue
        seen_genes.add(gene_name)
        gene_names.append(gene_name)
        files_by_gene[gene_name] = Path(gene_file.path)

    for expected_gene in expected_gene_names:
        if expected_gene not in seen_genes:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "expected_gene_not_configured",
                    f"Expected four-gene marker is not configured: {expected_gene}",
                    gene_name=expected_gene,
                )
            )

    taxa_by_gene: dict[str, tuple[str, ...]] = {}
    usable_by_gene: dict[str, tuple[str, ...]] = {}
    taxon_order: list[str] = []
    seen_taxa: set[str] = set()
    for gene_name in gene_names:
        read_result = read_fasta_taxa(files_by_gene[gene_name], gene_name)
        issues.extend(read_result.issues)
        taxa_by_gene[gene_name] = read_result.taxon_ids
        usable_by_gene[gene_name] = read_result.usable_taxon_ids
        for taxon_id in read_result.taxon_ids:
            if taxon_id not in seen_taxa:
                taxon_order.append(taxon_id)
                seen_taxa.add(taxon_id)

    registered = metadata.records_by_id
    alias_keys: defaultdict[str, set[str]] = defaultdict(set)
    for record in metadata.records:
        alias_keys[canonical_taxon_key(record.taxon_id)].add(record.taxon_id)
        alias_keys[canonical_taxon_key(record.display_name)].add(record.taxon_id)

    fasta_taxa = set(taxon_order)
    for taxon_id in taxon_order:
        if taxon_id in registered:
            continue
        candidates = sorted(alias_keys.get(canonical_taxon_key(taxon_id), set()))
        if len(candidates) == 1:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "inconsistent_taxon_id",
                    "FASTA name resembles a registered taxon but does not exactly match "
                    "its stable taxon_id; no automatic merge was performed",
                    taxon_id=taxon_id,
                    related_taxon_id=candidates[0],
                )
            )
        else:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "fasta_taxon_not_registered",
                    "FASTA taxon_id is not registered in taxa.tsv",
                    taxon_id=taxon_id,
                )
            )

    usable_taxa = {
        taxon_id
        for values in usable_by_gene.values()
        for taxon_id in values
    }
    for record in metadata.records:
        if record.taxon_id not in fasta_taxa:
            issues.append(
                TaxonAuditIssue(
                    "warning",
                    "metadata_taxon_absent_from_all_genes",
                    "taxa.tsv taxon is absent from every configured FASTA",
                    taxon_id=record.taxon_id,
                )
            )

    focal_taxa = metadata.focal_taxa
    if not focal_taxa:
        issues.append(
            TaxonAuditIssue(
                "error",
                "focal_taxon_not_defined",
                "taxa.tsv does not define any focal=yes taxon",
            )
        )
    for taxon_id in focal_taxa:
        if taxon_id not in usable_taxa:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "focal_taxon_missing",
                    "Focal taxon has no usable sequence in the configured FASTA files",
                    taxon_id=taxon_id,
                )
            )

    biological_outgroups = metadata.biological_outgroups
    if not biological_outgroups:
        issues.append(
            TaxonAuditIssue(
                "error",
                "biological_outgroup_not_defined",
                "taxa.tsv does not define any role=outgroup taxon",
            )
        )
    available_outgroups = tuple(
        taxon_id for taxon_id in biological_outgroups if taxon_id in usable_taxa
    )
    if biological_outgroups and not available_outgroups:
        issues.append(
            TaxonAuditIssue(
                "error",
                "biological_outgroup_missing",
                "No biological outgroup has a usable sequence in any configured gene",
            )
        )
    for taxon_id in available_outgroups:
        present_genes = [
            gene_name
            for gene_name in gene_names
            if taxon_id in set(usable_by_gene.get(gene_name, ()))
        ]
        if len(present_genes) < len(gene_names):
            issues.append(
                TaxonAuditIssue(
                    "info",
                    "outgroup_partial_gene_coverage",
                    "Biological outgroup has usable sequence for only part of the gene panel: "
                    + ", ".join(present_genes),
                    taxon_id=taxon_id,
                )
            )

    normalized_rooting = normalize_rooting_reference(rooting_reference)
    for taxon_id in normalized_rooting:
        if taxon_id not in biological_outgroups:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "rooting_reference_not_outgroup",
                    "rooting_reference taxon is not a biological outgroup",
                    taxon_id=taxon_id,
                )
            )
        if taxon_id not in usable_taxa:
            issues.append(
                TaxonAuditIssue(
                    "error",
                    "rooting_reference_missing",
                    "rooting_reference has no usable sequence in the configured FASTA files",
                    taxon_id=taxon_id,
                )
            )
    if len(normalized_rooting) > 1:
        issues.append(
            TaxonAuditIssue(
                "info",
                "rooting_clade_pending_monophyly_check",
                "Multi-taxon rooting_reference is an outgroup clade; monophyly and final "
                "rooting are deferred to Phase 7",
            )
        )
    elif not normalized_rooting and len(biological_outgroups) > 1:
        issues.append(
            TaxonAuditIssue(
                "info",
                "rooting_reference_not_selected",
                "Multiple biological outgroups are defined but no single taxon or clade "
                "has been selected as rooting_reference",
            )
        )

    metadata_order = [record.taxon_id for record in metadata.records]
    full_order = [*metadata_order, *(taxon for taxon in taxon_order if taxon not in registered)]
    return TaxonAuditResult(
        metadata=metadata,
        gene_names=tuple(gene_names),
        taxa_by_gene=taxa_by_gene,
        usable_taxa_by_gene=usable_by_gene,
        taxon_order=tuple(full_order),
        rooting_reference=normalized_rooting,
        issues=tuple(issues),
    )


def select_mrbayes_outgroup(
    biological_outgroups: Iterable[str],
    rooting_reference: str | Iterable[str] | None,
    available_taxa: Iterable[str],
) -> MrBayesOutgroupDecision:
    """Choose at most one legal MrBayes 3.2 outgroup command taxon."""
    biological = tuple(dict.fromkeys(str(item).strip() for item in biological_outgroups if str(item).strip()))
    rooting = normalize_rooting_reference(rooting_reference)
    available = set(available_taxa)
    if len(rooting) > 1:
        return MrBayesOutgroupDecision(
            biological,
            rooting,
            None,
            "rooting_reference_is_outgroup_clade; omit MrBayes outgroup command",
        )
    if len(rooting) == 1:
        taxon_id = rooting[0]
        if taxon_id not in biological:
            return MrBayesOutgroupDecision(
                biological,
                rooting,
                None,
                "single rooting_reference is not a biological outgroup",
            )
        if taxon_id not in available:
            return MrBayesOutgroupDecision(
                biological,
                rooting,
                None,
                "single rooting_reference is absent from the inference matrix",
            )
        return MrBayesOutgroupDecision(
            biological,
            rooting,
            taxon_id,
            "single rooting_reference is legal for MrBayes 3.2",
        )
    if len(biological) == 1 and biological[0] in available:
        return MrBayesOutgroupDecision(
            biological,
            (),
            biological[0],
            "single biological outgroup is legal for MrBayes 3.2",
        )
    if len(biological) > 1:
        return MrBayesOutgroupDecision(
            biological,
            (),
            None,
            "multiple biological outgroups require post-inference rooting; "
            "omit MrBayes outgroup command",
        )
    return MrBayesOutgroupDecision(
        biological,
        (),
        None,
        "no available biological outgroup; omit MrBayes outgroup command",
    )


def _format_taxon_list(taxon_ids: Iterable[str]) -> str:
    materialized = tuple(taxon_ids)
    return "".join(f"{taxon_id}\n" for taxon_id in materialized)


def make_taxon_gene_matrix_rows(result: TaxonAuditResult) -> list[dict[str, object]]:
    registered = result.metadata.records_by_id
    rows: list[dict[str, object]] = []
    for taxon_id in result.taxon_order:
        record = registered.get(taxon_id)
        row: dict[str, object] = {
            "schema_version": TAXON_GENE_MATRIX_SCHEMA_VERSION,
            "taxon_id": taxon_id,
            "display_name": record.display_name if record else "",
            "role": record.role if record else "",
            "focal": record.focal if record else "",
            "metadata_status": "registered" if record else "unregistered",
        }
        present_genes: list[str] = []
        missing_genes: list[str] = []
        for gene_name in result.gene_names:
            present = taxon_id in set(result.taxa_by_gene.get(gene_name, ()))
            row[gene_name] = "yes" if present else "no"
            (present_genes if present else missing_genes).append(gene_name)
        row["gene_count"] = len(present_genes)
        row["missing_genes"] = ",".join(missing_genes) if missing_genes else "none"
        rows.append(row)
    return rows


def write_taxon_audit_outputs(
    result: TaxonAuditResult,
    output_dir: str | Path,
) -> TaxonAuditPaths:
    """Write the six required Phase 2 audit outputs atomically."""
    paths = taxon_audit_paths(output_dir)
    paths.taxon_gene_matrix.parent.mkdir(parents=True, exist_ok=True)
    matrix_fields = [
        "schema_version",
        "taxon_id",
        "display_name",
        "role",
        "focal",
        "metadata_status",
        *result.gene_names,
        "gene_count",
        "missing_genes",
    ]
    _write_tsv_atomic(
        paths.taxon_gene_matrix,
        make_taxon_gene_matrix_rows(result),
        matrix_fields,
    )
    _write_text_atomic(paths.ingroup_taxa, _format_taxon_list(result.metadata.taxa_for_role("ingroup")))
    _write_text_atomic(paths.outgroup_taxa, _format_taxon_list(result.metadata.biological_outgroups))
    _write_text_atomic(paths.focal_taxa, _format_taxon_list(result.metadata.focal_taxa))
    _write_text_atomic(paths.unassigned_taxa, _format_taxon_list(result.metadata.taxa_for_role("unassigned")))
    report_issues = list(result.issues)
    report_issues.append(
        TaxonAuditIssue(
            "info",
            "audit_summary",
            f"status={'pass' if result.passed else 'fail'}; "
            f"errors={result.error_count}; warnings={result.warning_count}",
        )
    )
    _write_tsv_atomic(
        paths.validation_report,
        (issue.to_row() for issue in report_issues),
        (
            "schema_version",
            "severity",
            "code",
            "taxon_id",
            "gene_name",
            "related_taxon_id",
            "message",
        ),
    )
    return paths


def taxon_audit_paths(output_dir: str | Path) -> TaxonAuditPaths:
    """Return the stable Phase 2 output paths without writing files."""
    output = Path(output_dir).expanduser().resolve()
    return TaxonAuditPaths(
        taxon_gene_matrix=output / "taxon_gene_matrix.tsv",
        ingroup_taxa=output / "ingroup_taxa.txt",
        outgroup_taxa=output / "outgroup_taxa.txt",
        focal_taxa=output / "focal_taxa.txt",
        unassigned_taxa=output / "unassigned_taxa.txt",
        validation_report=output / "taxon_metadata_validation_report.tsv",
    )

"""Accession parsing, annotation review, confirmation, and audit outputs."""

from __future__ import annotations

import csv
import hashlib
import io
import re
import zipfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass, replace
from enum import Enum
from pathlib import Path
from typing import Iterable, Mapping

from .gene_identification import GENE_NAMES, GeneName, identify_record_targets
from .input_standardization import (
    FastaRecord,
    InputStandardizationError,
    _write_fasta,
    parse_fasta_text,
    read_fasta,
)
from .ncbi_records import NcbiRecord
from .project import ProjectStore, project_value_to_path
from .project_scope import ProjectScope
from .taxa import TaxonRecord, read_taxa_tsv, write_taxa_tsv


ALLOWED_EXPECTED_GENES = frozenset({*GENE_NAMES, "auto"})
ALLOWED_ROLES = frozenset({"ingroup", "outgroup", "unassigned"})
ACCESSION_RE = re.compile(r"^[A-Za-z]{1,8}_?[A-Za-z0-9]*\d+(?:\.\d+)?$")


class AccessionInputError(RuntimeError):
    pass


class AccessionStatus(str, Enum):
    CONFIRMED = "CONFIRMED"
    NEEDS_REVIEW = "NEEDS_REVIEW"
    FAILED = "FAILED"
    DUPLICATE = "DUPLICATE"
    VERSION_UPDATE = "VERSION_UPDATE"


@dataclass(frozen=True)
class AccessionRequest:
    accession: str
    expected_gene: str = "auto"
    role: str = "unassigned"
    taxon_id: str = ""
    display_name: str = ""
    notes: str = ""

    def __post_init__(self) -> None:
        if not ACCESSION_RE.fullmatch(self.accession):
            raise AccessionInputError(f"Invalid accession: {self.accession}")
        if self.expected_gene not in ALLOWED_EXPECTED_GENES:
            raise AccessionInputError(
                f"Invalid expected_gene {self.expected_gene!r}; allowed: "
                + ", ".join(sorted(ALLOWED_EXPECTED_GENES))
            )
        if self.role not in ALLOWED_ROLES:
            raise AccessionInputError(
                f"Invalid role {self.role!r}; allowed: ingroup, outgroup, unassigned"
            )

    @property
    def accession_base(self) -> str:
        return self.accession.split(".", 1)[0]

    @property
    def version_number(self) -> int | None:
        if "." not in self.accession:
            return None
        try:
            return int(self.accession.rsplit(".", 1)[1])
        except ValueError:
            return None


@dataclass(frozen=True)
class AccessionCandidate:
    request: AccessionRequest
    accession_version: str
    organism: str
    gene: str
    sequence: str
    feature_coordinates: str
    strand: int | None
    record_type: str
    taxonomy: tuple[str, ...]
    definition: str
    molecule_type: str
    extraction_method: str
    suggested_role: str
    warnings: tuple[str, ...]
    status: AccessionStatus
    review_reason: str = ""
    transl_tables: tuple[str, ...] = ()
    codon_start: int = 1

    @property
    def extraction_id(self) -> str:
        suffix = self.feature_coordinates or "record"
        safe = re.sub(r"[^A-Za-z0-9]+", "_", suffix).strip("_")
        return f"{self.accession_version}:{self.gene or 'UNKNOWN'}:{safe}"


def _normalize_expected_gene(value: str) -> str:
    text = value.strip()
    if not text or text.lower() == "auto":
        return "auto"
    aliases = {"CO1": "COI", "COX1": "COI", "COI": "COI"}
    return aliases.get(text.upper(), text.upper())


def parse_accession_text(text: str) -> tuple[AccessionRequest, ...]:
    tokens = [
        token.strip()
        for token in re.split(r"[\s,;]+", text)
        if token.strip()
    ]
    return tuple(AccessionRequest(token) for token in tokens)


def _request_from_row(row: Mapping[str, object]) -> AccessionRequest:
    normalized = {
        str(key).strip().casefold(): str(value or "").strip()
        for key, value in row.items()
        if key is not None
    }
    return AccessionRequest(
        accession=normalized.get("accession", ""),
        expected_gene=_normalize_expected_gene(normalized.get("expected_gene", "auto")),
        role=normalized.get("role", "unassigned").lower(),
        taxon_id=normalized.get("taxon_id", ""),
        display_name=normalized.get("display_name", ""),
        notes=normalized.get("notes", ""),
    )


def _row_has_accession(row: Mapping[str, object]) -> bool:
    return any(
        str(key).strip().casefold() == "accession" and str(value or "").strip()
        for key, value in row.items()
        if key is not None
    )


def read_accession_file(path: str | Path) -> tuple[AccessionRequest, ...]:
    """Read either a simple accession list or the legacy metadata table.

    A plain TXT/TSV/CSV file may contain one accession per line without a
    header.  Whitespace, commas, and semicolons are also accepted.  The older
    tabular format beginning with an ``accession`` column remains supported so
    existing projects keep their optional gene, role, and taxon metadata.
    """
    source = Path(path).expanduser().resolve()
    if source.suffix.casefold() == ".xlsx":
        return _read_accession_xlsx(source)
    try:
        text = source.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeError) as error:
        raise AccessionInputError(f"Could not read accession file: {source}") from error

    lines = [
        line
        for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if not lines:
        raise AccessionInputError(f"No accession numbers found in: {source}")

    first_line = lines[0].strip()
    delimiter = "\t" if "\t" in first_line else "," if "," in first_line else None
    if delimiter is not None:
        first_fields = next(csv.reader([first_line], delimiter=delimiter))
        has_metadata_header = any(
            field.strip().casefold() == "accession" for field in first_fields
        )
    else:
        has_metadata_header = False

    if has_metadata_header:
        reader = csv.DictReader(io.StringIO("\n".join(lines)), delimiter=delimiter)
        requests = tuple(
            _request_from_row(row)
            for row in reader
            if _row_has_accession(row)
        )
    else:
        header_aliases = {"accession", "accessions", "sequence_id", "序列号"}
        content_lines = lines[1:] if first_line.casefold() in header_aliases else lines
        requests = parse_accession_text("\n".join(content_lines))

    if not requests:
        raise AccessionInputError(f"No accession numbers found in: {source}")
    return requests


def _read_accession_xlsx(source: Path) -> tuple[AccessionRequest, ...]:
    """Read the first worksheet of a simple Excel accession table.

    This deliberately uses the XLSX XML format directly so spreadsheet input
    does not add a heavy runtime dependency to ARKHE.
    """
    namespace = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    try:
        with zipfile.ZipFile(source) as archive:
            shared: list[str] = []
            if "xl/sharedStrings.xml" in archive.namelist():
                tree = ET.fromstring(archive.read("xl/sharedStrings.xml"))
                for item in tree.findall("x:si", namespace):
                    shared.append("".join(node.text or "" for node in item.findall(".//x:t", namespace)))
            sheet_names = sorted(
                name for name in archive.namelist()
                if name.startswith("xl/worksheets/sheet") and name.endswith(".xml")
            )
            if not sheet_names:
                raise AccessionInputError(f"Excel workbook has no worksheet: {source}")
            sheet = ET.fromstring(archive.read(sheet_names[0]))
    except (OSError, zipfile.BadZipFile, ET.ParseError, KeyError) as error:
        raise AccessionInputError(f"Could not read Excel accession table: {source}") from error

    rows: list[list[str]] = []
    for row in sheet.findall(".//x:sheetData/x:row", namespace):
        values: list[str] = []
        for cell in row.findall("x:c", namespace):
            reference = cell.attrib.get("r", "A1")
            letters = "".join(char for char in reference if char.isalpha()) or "A"
            column = 0
            for char in letters.upper():
                column = column * 26 + ord(char) - ord("A") + 1
            while len(values) < column:
                values.append("")
            kind = cell.attrib.get("t", "")
            value_node = cell.find("x:v", namespace)
            if kind == "inlineStr":
                text = "".join(node.text or "" for node in cell.findall(".//x:t", namespace))
            else:
                text = value_node.text if value_node is not None and value_node.text else ""
                if kind == "s" and text:
                    try:
                        text = shared[int(text)]
                    except (ValueError, IndexError):
                        text = ""
            values[column - 1] = text.strip()
        if any(values):
            rows.append(values)
    if not rows:
        raise AccessionInputError(f"No accession numbers found in: {source}")
    header = [value.strip().casefold() for value in rows[0]]
    if "accession" in header:
        requests = tuple(
            _request_from_row({
                header[index]: row[index] if index < len(row) else ""
                for index in range(len(header))
            })
            for row in rows[1:]
            if any(row)
        )
    else:
        requests = parse_accession_text("\n".join(row[0] for row in rows if row))
    if not requests:
        raise AccessionInputError(f"No accession numbers found in: {source}")
    return requests


def read_accession_tsv(path: str | Path) -> tuple[AccessionRequest, ...]:
    """Backward-compatible alias for accession files used by older callers."""
    return read_accession_file(path)


def _record_lookup(records: Iterable[NcbiRecord]) -> dict[str, NcbiRecord]:
    lookup: dict[str, NcbiRecord] = {}
    for record in records:
        lookup[record.accession] = record
        lookup[record.accession_version] = record
    return lookup


def _suggest_role(record: NcbiRecord, target_clade: str) -> str:
    if not target_clade.strip():
        return "unassigned"
    target = target_clade.casefold()
    values = (record.organism, *record.taxonomy)
    return "ingroup_candidate" if any(target in value.casefold() for value in values) else "unassigned"


def assess_accessions(
    requests: Iterable[AccessionRequest],
    records: Iterable[NcbiRecord],
    *,
    failures: Mapping[str, str] | None = None,
    target_clade: str = "",
) -> tuple[AccessionCandidate, ...]:
    """Assess annotation evidence without writing any final FASTA."""
    lookup = _record_lookup(records)
    failed = dict(failures or {})
    seen_exact: set[str] = set()
    versions_by_base: dict[str, list[AccessionRequest]] = {}
    request_values = tuple(requests)
    for request in request_values:
        versions_by_base.setdefault(request.accession_base, []).append(request)
    highest_versions = {
        base: max(
            (request.version_number for request in values if request.version_number is not None),
            default=None,
        )
        for base, values in versions_by_base.items()
    }
    results: list[AccessionCandidate] = []
    for request in request_values:
        if request.accession in seen_exact:
            results.append(
                AccessionCandidate(
                    request, request.accession, "", "", "", "", None, "unknown", (), "", "",
                    "none", "unassigned", ("duplicate accession",), AccessionStatus.DUPLICATE,
                    "Exact accession was supplied more than once",
                )
            )
            continue
        seen_exact.add(request.accession)
        highest = highest_versions[request.accession_base]
        if request.version_number is not None and highest is not None and request.version_number < highest:
            results.append(
                AccessionCandidate(
                    request, request.accession, "", "", "", "", None, "unknown", (), "", "",
                    "none", "unassigned", ("newer accession version also supplied",),
                    AccessionStatus.VERSION_UPDATE,
                    f"Version {highest} supersedes requested version {request.version_number}",
                )
            )
            continue
        record = lookup.get(request.accession) or lookup.get(request.accession_base)
        if record is None:
            reason = failed.get(request.accession) or failed.get(request.accession_base) or "No GenBank record"
            results.append(
                AccessionCandidate(
                    request, request.accession, "", "", "", "", None, "unknown", (), "", "",
                    "none", "unassigned", (reason,), AccessionStatus.FAILED, reason,
                )
            )
            continue
        matches = identify_record_targets(record)
        if request.expected_gene != "auto":
            matching = tuple(match for match in matches if match.gene == request.expected_gene)
            if not matching:
                detected = ", ".join(sorted({match.gene for match in matches})) or "none"
                reason = f"expected_gene={request.expected_gene} conflicts with annotated targets: {detected}"
                results.append(
                    AccessionCandidate(
                        request, record.accession_version, record.organism, "", "", "", None,
                        record.record_type, record.taxonomy, record.definition, record.molecule_type,
                        "none", _suggest_role(record, target_clade), (reason,),
                        AccessionStatus.NEEDS_REVIEW, reason,
                    )
                )
                continue
            matches = matching
        if not matches:
            reason = "No reliable target-gene feature annotation"
            results.append(
                AccessionCandidate(
                    request, record.accession_version, record.organism, "", "", "", None,
                    record.record_type, record.taxonomy, record.definition, record.molecule_type,
                    "none", _suggest_role(record, target_clade), (reason,),
                    AccessionStatus.NEEDS_REVIEW, reason,
                )
            )
            continue
        duplicate_gene_counts = {
            gene: sum(match.gene == gene for match in matches) for gene in GENE_NAMES
        }
        for match in matches:
            ambiguous = duplicate_gene_counts[match.gene] > 1
            status = AccessionStatus.NEEDS_REVIEW if ambiguous else AccessionStatus.CONFIRMED
            reason = (
                f"Multiple annotated {match.gene} features require manual selection"
                if ambiguous else ""
            )
            method = "feature_extract_reverse_complement" if match.feature.strand == -1 else "feature_extract"
            results.append(
                AccessionCandidate(
                    request=request,
                    accession_version=record.accession_version,
                    organism=record.organism,
                    gene=match.gene,
                    sequence=match.feature.sequence,
                    feature_coordinates=match.feature.coordinates,
                    transl_tables=(match.feature.qualifiers.get("transl_table", ()) if match.feature.feature_type.lower() == "cds" else ()),
                    codon_start=int(match.feature.qualifiers.get("codon_start", ("1",))[0]),
                    strand=match.feature.strand,
                    record_type=record.record_type,
                    taxonomy=record.taxonomy,
                    definition=record.definition,
                    molecule_type=record.molecule_type,
                    extraction_method=method,
                    suggested_role=_suggest_role(record, target_clade),
                    warnings=((reason,) if reason else ()),
                    status=status,
                    review_reason=reason,
                )
            )
    return tuple(results)


def _candidate_row(candidate: AccessionCandidate) -> dict[str, str | int]:
    return {
        "accession": candidate.request.accession,
        "accession_version": candidate.accession_version,
        "species": candidate.organism,
        "recognized_gene": candidate.gene,
        "extracted_length": len(candidate.sequence),
        "record_type": candidate.record_type,
        "taxonomy": ";".join(candidate.taxonomy),
        "definition": candidate.definition,
        "molecule_type": candidate.molecule_type,
        "suggested_role": candidate.suggested_role,
        "requested_role": candidate.request.role,
        "feature_coordinates": candidate.feature_coordinates,
        "transl_table": ";".join(candidate.transl_tables),
        "strand": "" if candidate.strand is None else candidate.strand,
        "extraction_method": candidate.extraction_method,
        "warning": "; ".join(candidate.warnings),
        "final_status": candidate.status.value,
        "review_reason": candidate.review_reason,
    }


def _write_tsv(
    path: Path,
    rows: Iterable[Mapping[str, object]],
    fieldnames: tuple[str, ...],
    *,
    scope: ProjectScope,
) -> Path:
    path = scope.require(path, purpose="accession audit table")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def write_accession_audit(
    project_root: str | Path,
    original_text: str,
    candidates: Iterable[AccessionCandidate],
) -> dict[str, Path]:
    scope = ProjectScope(Path(project_root))
    values = tuple(candidates)
    original = scope.require(
        "input/accessions/accessions.original.txt",
        purpose="original accession input",
    )
    rows = tuple(_candidate_row(candidate) for candidate in values)
    fields = tuple(rows[0]) if rows else tuple(_candidate_row(
        AccessionCandidate(AccessionRequest("AB1"), "", "", "", "", "", None, "", (), "", "", "", "", (), AccessionStatus.FAILED)
    ))
    metadata_dir = scope.require("input/metadata", purpose="accession metadata directory")
    table_paths = {
        name: scope.require(
            metadata_dir / filename,
            purpose=f"accession {name} table",
        )
        for name, filename in {
            "lookup": "accession_lookup.tsv",
            "metadata": "accession_metadata.tsv",
            "extraction": "feature_extraction.tsv",
            "failed": "failed_accessions.tsv",
            "review": "review_required.tsv",
        }.items()
    }
    signature_lines = [original_text]
    for row in rows:
        signature_lines.append(
            "\t".join(str(row.get(field, "")) for field in fields)
        )
    batch_id = hashlib.sha256(
        "\n".join(signature_lines).encode("utf-8")
    ).hexdigest()[:12]
    archive = scope.require(
        Path("input") / "accessions" / "imports" / batch_id,
        purpose="accession audit archive",
    )
    archive_paths = {
        name: scope.require(
            archive / path.name,
            purpose=f"archived accession {name}",
        )
        for name, path in {"original": original, **table_paths}.items()
    }

    # Validate every destination before the first project write so a bad
    # symlink cannot leave a partly written accession import.
    original.parent.mkdir(parents=True, exist_ok=True)
    original.write_text(original_text.rstrip() + "\n", encoding="utf-8")
    lookup = _write_tsv(table_paths["lookup"], rows, fields, scope=scope)
    metadata = _write_tsv(table_paths["metadata"], rows, fields, scope=scope)
    extraction = _write_tsv(
        table_paths["extraction"],
        (row for candidate, row in zip(values, rows) if candidate.sequence),
        fields,
        scope=scope,
    )
    failed = _write_tsv(
        table_paths["failed"],
        (row for candidate, row in zip(values, rows) if candidate.status is AccessionStatus.FAILED),
        fields,
        scope=scope,
    )
    review = _write_tsv(
        table_paths["review"],
        (
            row
            for candidate, row in zip(values, rows)
            if candidate.status in {
                AccessionStatus.NEEDS_REVIEW,
                AccessionStatus.DUPLICATE,
                AccessionStatus.VERSION_UPDATE,
            }
        ),
        fields,
        scope=scope,
    )
    outputs = {
        "original": original,
        "lookup": lookup,
        "metadata": metadata,
        "extraction": extraction,
        "failed": failed,
        "review": review,
    }
    archive.mkdir(parents=True, exist_ok=True)
    for name, path in outputs.items():
        archive_paths[name].write_bytes(path.read_bytes())
    return outputs


def _safe_taxon_id(candidate: AccessionCandidate) -> str:
    if candidate.request.taxon_id:
        return candidate.request.taxon_id
    organism = re.sub(r"[^A-Za-z0-9]+", "_", candidate.organism).strip("_")
    accession = re.sub(r"[^A-Za-z0-9]+", "_", candidate.accession_version).strip("_")
    value = f"{organism}_{accession}" if organism else accession
    if not value or not value[0].isalpha():
        value = "Taxon_" + value
    return value


def confirm_accession_candidates(
    store: ProjectStore,
    candidates: Iterable[AccessionCandidate],
    approved_extraction_ids: Iterable[str],
) -> dict[str, Path]:
    """Write only explicitly approved, annotation-confirmed candidates."""
    scope = ProjectScope(store.project_root)
    approved = set(approved_extraction_ids)
    selected = tuple(
        candidate
        for candidate in candidates
        if candidate.extraction_id in approved
        and candidate.status is AccessionStatus.CONFIRMED
        and candidate.gene in GENE_NAMES
        and candidate.sequence
    )
    if not selected:
        return {}
    seen_gene_taxon: set[tuple[str, str]] = set()
    taxon_design: dict[str, tuple[str, str]] = {}
    for candidate in selected:
        taxon_id = _safe_taxon_id(candidate)
        key = (candidate.gene, taxon_id)
        if key in seen_gene_taxon:
            raise AccessionInputError(
                f"Duplicate approved taxon_id for {candidate.gene}: {taxon_id}"
            )
        seen_gene_taxon.add(key)
        design = (candidate.organism, candidate.request.role)
        previous = taxon_design.get(taxon_id)
        if previous is not None and previous != design:
            raise AccessionInputError(
                f"Conflicting approved taxon_id definition: {taxon_id}"
            )
        taxon_design[taxon_id] = design
    project = store.load()
    configured = {gene.gene_name: gene for gene in project.genes}
    metadata_path = scope.require(
        store.taxon_metadata_path(),
        purpose="taxon metadata",
    )
    existing_taxa = read_taxa_tsv(metadata_path).records_by_id
    merged_taxa = dict(existing_taxa)
    prepared_outputs: dict[str, tuple[FastaRecord, ...]] = {}

    # Build and validate the complete merge before changing formal project data.
    for gene in GENE_NAMES:
        gene_values = tuple(candidate for candidate in selected if candidate.gene == gene)
        if not gene_values:
            continue
        configured_path = (
            project_value_to_path(configured[gene].input_file, store.project_root)
            if gene in configured and configured[gene].input_file
            else store.project_root / "input" / "raw" / f"{gene}.fasta"
        )
        try:
            existing_records = read_fasta(configured_path) if configured_path.is_file() else ()
        except InputStandardizationError as error:
            raise AccessionInputError(
                f"Existing {gene} FASTA cannot be merged safely: {error}"
            ) from error
        existing_by_id = {record.taxon_id: record for record in existing_records}
        additions: list[FastaRecord] = []
        for candidate in gene_values:
            taxon_id = _safe_taxon_id(candidate)
            try:
                record = parse_fasta_text(
                    f">{taxon_id}\n{candidate.sequence}\n"
                )[0]
            except InputStandardizationError as error:
                raise AccessionInputError(
                    f"Invalid confirmed sequence for {gene}/{taxon_id}: {error}"
                ) from error
            previous_record = existing_by_id.get(taxon_id)
            if previous_record is not None:
                if previous_record.sequence != record.sequence:
                    raise AccessionInputError(
                        f"Existing taxon_id has a different sequence for {gene}: {taxon_id}"
                    )
                continue
            existing_by_id[taxon_id] = record
            additions.append(record)
        prepared_outputs[gene] = (*existing_records, *additions)

    for candidate in selected:
        taxon_id = _safe_taxon_id(candidate)
        display_name = candidate.request.display_name or candidate.organism or taxon_id
        previous = existing_taxa.get(taxon_id)
        merged_taxa[taxon_id] = (
            previous
            if previous is not None
            else TaxonRecord(
                taxon_id=taxon_id,
                display_name=display_name,
                role=candidate.request.role,
                focal="no",
                notes=candidate.request.notes or f"NCBI {candidate.accession_version}",
            )
        )

    output_paths = {
        gene: (
            scope.require(
                f"input/raw/{gene}.fasta",
                purpose="confirmed accession raw FASTA",
            ),
            scope.require(
                f"input/cleaned/{gene}.fasta",
                purpose="confirmed accession clean FASTA",
            ),
        )
        for gene in prepared_outputs
    }
    outputs: dict[str, Path] = {}
    for gene, records in prepared_outputs.items():
        raw_path, clean_path = output_paths[gene]
        _write_fasta(raw_path, records, scope=scope)
        _write_fasta(clean_path, records, scope=scope)
        outputs[gene] = raw_path
    write_taxa_tsv(metadata_path, merged_taxa.values())
    genes = tuple(
        replace(
            gene,
            input_file=(
                f"input/raw/{gene.gene_name}.fasta"
                if gene.gene_name in outputs
                else gene.input_file
            ),
        )
        for gene in project.genes
    )
    evidence = dict(project.analysis_defaults.get("accession_coi", {}))
    for candidate in selected:
        if candidate.gene == "COI":
            digest = hashlib.sha256(candidate.sequence.upper().encode("ascii")).hexdigest()
            evidence[f"{_safe_taxon_id(candidate)}:{digest}"] = {
                "accession": candidate.accession_version, "tables": list(candidate.transl_tables),
                "codon_start": candidate.codon_start,
            }
    store.update(
        analysis_defaults={**project.analysis_defaults, "accession_coi": evidence},
        genes=genes,
        input_sources=tuple(dict.fromkeys((*project.input_sources, "accession"))),
    )
    return outputs

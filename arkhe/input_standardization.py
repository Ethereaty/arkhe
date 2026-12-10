"""Copy, validate, and standardize local four-gene FASTA inputs."""

from __future__ import annotations

import csv
import hashlib
import os
import re
import shutil
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterable, Mapping

from .gene_identification import GENE_NAMES
from .project import ProjectStore, project_value_to_path
from .project_scope import ProjectScope
from .taxa import TaxonRecord, read_taxa_tsv, write_taxa_tsv


DNA_SYMBOLS = frozenset("ACGTURYSWKMBDHVN?-")


class InputStandardizationError(RuntimeError):
    pass


@dataclass(frozen=True)
class FastaRecord:
    taxon_id: str
    display_name: str
    sequence: str
    original_header: str


@dataclass(frozen=True)
class StandardizedGeneInput:
    gene: str
    source_path: Path
    original_copy: Path
    raw_fasta: Path
    clean_fasta: Path
    source_sha256: str
    records: tuple[FastaRecord, ...]
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class StandardizationResult:
    genes: tuple[StandardizedGeneInput, ...]
    name_mapping: Path
    missing_genes: tuple[str, ...]
    cross_gene_warnings: tuple[str, ...]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _stable_taxon_id(header: str) -> str:
    first = header.split()[0] if header.split() else ""
    value = re.sub(r"[^A-Za-z0-9]+", "_", first).strip("_")
    if not value:
        raise InputStandardizationError(f"FASTA header has no usable taxon ID: {header!r}")
    if not value[0].isalpha():
        value = "Taxon_" + value
    return value


def parse_fasta_text(text: str) -> tuple[FastaRecord, ...]:
    records: list[FastaRecord] = []
    header: str | None = None
    sequence: list[str] = []

    def finish() -> None:
        if header is None:
            return
        normalized = "".join(sequence).replace(" ", "").upper().replace("U", "T")
        if not normalized:
            raise InputStandardizationError(f"Empty sequence: {header}")
        illegal = sorted(set(normalized) - DNA_SYMBOLS)
        if illegal:
            raise InputStandardizationError(
                f"Illegal FASTA characters for {header}: {''.join(illegal)}"
            )
        records.append(
            FastaRecord(
                taxon_id=_stable_taxon_id(header),
                display_name=header,
                sequence=normalized,
                original_header=header,
            )
        )

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            finish()
            header = line[1:].strip()
            if not header:
                raise InputStandardizationError("FASTA contains an empty header")
            sequence = []
        elif header is None:
            raise InputStandardizationError("Sequence text appears before the first FASTA header")
        else:
            sequence.append(line)
    finish()
    if not records:
        raise InputStandardizationError("No FASTA records found")
    ids = [record.taxon_id for record in records]
    duplicates = sorted({taxon_id for taxon_id in ids if ids.count(taxon_id) > 1})
    if duplicates:
        raise InputStandardizationError(
            "Duplicate taxon_id after header normalization: " + ", ".join(duplicates)
        )
    return tuple(records)


def read_fasta(path: str | Path) -> tuple[FastaRecord, ...]:
    source = Path(path).expanduser().resolve()
    try:
        return parse_fasta_text(source.read_text(encoding="utf-8-sig"))
    except OSError as error:
        raise InputStandardizationError(f"Could not read FASTA: {source}") from error


def _write_fasta(
    path: Path,
    records: Iterable[FastaRecord],
    *,
    scope: ProjectScope,
) -> Path:
    path = scope.require(path, purpose="FASTA output")
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    for record in records:
        lines.extend((f">{record.taxon_id}", record.sequence))
    payload = "\n".join(lines) + "\n"
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return path


def _copy_original(
    source: Path,
    destination_dir: Path,
    gene: str,
    digest: str,
    *,
    scope: ProjectScope,
) -> Path:
    destination_dir = scope.require(
        destination_dir,
        purpose="original FASTA directory",
    )
    destination_dir.mkdir(parents=True, exist_ok=True)
    destination = scope.require(
        destination_dir / f"{gene}.{digest[:12]}.{source.name}",
        purpose="original FASTA copy",
    )
    if destination.exists():
        if sha256_file(destination) != digest:
            raise InputStandardizationError(f"Original-copy collision: {destination}")
        return destination
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination_dir,
    )
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        shutil.copy2(source, temporary)
        if sha256_file(temporary) != digest:
            raise InputStandardizationError(f"Copied FASTA hash mismatch: {source}")
        os.replace(temporary, destination)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return destination


def _merge_taxa(
    store: ProjectStore,
    records: Iterable[FastaRecord],
    *,
    focal_ids: set[str] | None = None,
) -> None:
    scope = ProjectScope(store.project_root)
    metadata_path = scope.require(
        store.taxon_metadata_path(),
        purpose="taxon metadata",
    )
    existing = read_taxa_tsv(metadata_path).records_by_id
    focal = focal_ids or set()
    for record in records:
        previous = existing.get(record.taxon_id)
        existing[record.taxon_id] = TaxonRecord(
            taxon_id=record.taxon_id,
            display_name=(previous.display_name if previous else record.display_name),
            role=(previous.role if previous else "unassigned"),
            focal=("yes" if record.taxon_id in focal else previous.focal if previous else "no"),
            notes=(previous.notes if previous else "Local FASTA input"),
        )
    write_taxa_tsv(metadata_path, existing.values())


def standardize_local_fastas(
    store: ProjectStore,
    gene_files: Mapping[str, str | Path],
    *,
    focal_taxa: Iterable[str] = (),
) -> StandardizationResult:
    """Copy selected files and create project-owned raw/clean FASTA files."""
    unknown = sorted(set(gene_files) - set(GENE_NAMES))
    if unknown:
        raise InputStandardizationError("Unknown genes: " + ", ".join(unknown))
    scope = ProjectScope(store.project_root)
    focal = set(focal_taxa)
    project = store.load()
    configured = {gene.gene_name: gene for gene in project.genes}
    prepared: list[
        tuple[
            str,
            Path,
            str,
            tuple[FastaRecord, ...],
            tuple[FastaRecord, ...],
            tuple[str, ...],
        ]
    ] = []

    # Validate the complete batch before creating or changing project files.
    for gene in GENE_NAMES:
        if gene not in gene_files or not str(gene_files[gene]).strip():
            continue
        source = Path(gene_files[gene]).expanduser().resolve()
        if not source.is_file():
            raise InputStandardizationError(f"Local FASTA does not exist: {source}")
        before_hash = sha256_file(source)
        records = read_fasta(source)
        imported = tuple(
            sorted(
                records,
                key=lambda record: (record.taxon_id not in focal, records.index(record)),
            )
        )
        configured_path = (
            project_value_to_path(configured[gene].input_file, store.project_root)
            if gene in configured and configured[gene].input_file
            else store.project_root / "input" / "raw" / f"{gene}.fasta"
        )
        existing = read_fasta(configured_path) if configured_path.is_file() else ()
        existing_by_id = {record.taxon_id: record for record in existing}
        additions: list[FastaRecord] = []
        for record in imported:
            previous = existing_by_id.get(record.taxon_id)
            if previous is not None:
                if previous.sequence != record.sequence:
                    raise InputStandardizationError(
                        f"Existing taxon_id has a different sequence for {gene}: "
                        f"{record.taxon_id}"
                    )
                continue
            existing_by_id[record.taxon_id] = record
            additions.append(record)
        combined = (*existing, *additions)
        warnings = tuple(
            value
            for value in (
                "input contains gap characters"
                if any("-" in record.sequence for record in combined)
                else "",
            )
            if value
        )
        prepared.append((gene, source, before_hash, imported, combined, warnings))

    if not prepared:
        raise InputStandardizationError("At least one local FASTA file is required")
    for _gene, source, before_hash, _imported, _combined, _warnings in prepared:
        if sha256_file(source) != before_hash:
            raise InputStandardizationError(f"Source FASTA changed during import: {source}")

    all_records = tuple(
        record
        for _gene, _source, _digest, _imported, combined, _warnings in prepared
        for record in combined
    )
    metadata_path = scope.require(
        store.taxon_metadata_path(),
        purpose="taxon metadata",
    )
    merged_taxa = read_taxa_tsv(metadata_path).records_by_id
    for record in all_records:
        previous = merged_taxa.get(record.taxon_id)
        merged_taxa[record.taxon_id] = TaxonRecord(
            taxon_id=record.taxon_id,
            display_name=(previous.display_name if previous else record.display_name),
            role=(previous.role if previous else "unassigned"),
            focal=("yes" if record.taxon_id in focal else previous.focal if previous else "no"),
            notes=(previous.notes if previous else "Local FASTA input"),
        )

    write_paths: dict[str, tuple[Path, Path, Path]] = {}
    for gene, _source, _before_hash, _imported, _combined, _warnings in prepared:
        write_paths[gene] = (
            scope.require("input/original", purpose="original FASTA directory"),
            scope.require(
                f"input/raw/{gene}.fasta",
                purpose="standardized raw FASTA",
            ),
            scope.require(
                f"input/cleaned/{gene}.fasta",
                purpose="standardized clean FASTA",
            ),
        )
    mapping_path = scope.require(
        "input/metadata/local_fasta_name_mapping.tsv",
        purpose="local FASTA mapping",
    )

    results: list[StandardizedGeneInput] = []
    mapping_rows: list[dict[str, str]] = []
    taxa_by_gene: dict[str, set[str]] = {}
    for gene, source, before_hash, imported, combined, warnings in prepared:
        original_dir, raw_path, clean_path = write_paths[gene]
        copied = _copy_original(
            source,
            original_dir,
            gene,
            before_hash,
            scope=scope,
        )
        _write_fasta(raw_path, combined, scope=scope)
        _write_fasta(clean_path, combined, scope=scope)
        result = StandardizedGeneInput(
            gene=gene,
            source_path=source,
            original_copy=copied,
            raw_fasta=raw_path,
            clean_fasta=clean_path,
            source_sha256=before_hash,
            records=combined,
            warnings=warnings,
        )
        results.append(result)
        taxa_by_gene[gene] = {record.taxon_id for record in combined}
        for record in imported:
            mapping_rows.append(
                {
                    "gene": gene,
                    "source_path": str(source),
                    "source_sha256": before_hash,
                    "original_copy": scope.relative(copied),
                    "original_header": record.original_header,
                    "taxon_id": record.taxon_id,
                    "standard_raw": scope.relative(raw_path),
                    "standard_clean": scope.relative(clean_path),
                }
            )
    write_taxa_tsv(metadata_path, merged_taxa.values())
    mapping_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = (
        "gene",
        "source_path",
        "source_sha256",
        "original_copy",
        "original_header",
        "taxon_id",
        "standard_raw",
        "standard_clean",
    )
    existing_mapping_rows: list[dict[str, str]] = []
    if mapping_path.is_file():
        with mapping_path.open("r", encoding="utf-8", newline="") as handle:
            existing_mapping_rows.extend(csv.DictReader(handle, delimiter="\t"))
    unique_mapping_rows: dict[tuple[str, str, str, str], dict[str, str]] = {}
    for row in (*existing_mapping_rows, *mapping_rows):
        key = (
            row.get("gene", ""),
            row.get("source_sha256", ""),
            row.get("original_header", ""),
            row.get("taxon_id", ""),
        )
        unique_mapping_rows[key] = row
    with mapping_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(unique_mapping_rows.values())

    all_taxa = set().union(*taxa_by_gene.values())
    cross_gene_warnings = tuple(
        f"{taxon_id} is missing from: "
        + ", ".join(gene for gene in GENE_NAMES if gene in taxa_by_gene and taxon_id not in taxa_by_gene[gene])
        for taxon_id in sorted(all_taxa)
        if any(taxon_id not in values for values in taxa_by_gene.values())
    )
    result_by_gene = {result.gene: result for result in results}
    store.update(
        genes=tuple(
            replace(
                gene,
                input_file=(
                    f"input/raw/{gene.gene_name}.fasta"
                    if gene.gene_name in result_by_gene else gene.input_file
                ),
            )
            for gene in project.genes
        ),
        input_sources=tuple(dict.fromkeys((*project.input_sources, "local_fasta"))),
    )
    return StandardizationResult(
        genes=tuple(results),
        name_mapping=mapping_path,
        missing_genes=tuple(gene for gene in GENE_NAMES if gene not in result_by_gene),
        cross_gene_warnings=cross_gene_warnings,
    )


def add_local_focal_sequences(
    store: ProjectStore,
    gene_fasta_text: Mapping[str, str],
) -> dict[str, Path]:
    """Add focal records atomically while preserving existing gene inputs."""
    scope = ProjectScope(store.project_root)
    project = store.load()
    configured = {gene.gene_name: gene for gene in project.genes}
    prepared: list[
        tuple[
            str,
            str,
            str,
            Path,
            tuple[FastaRecord, ...],
            tuple[FastaRecord, ...],
            tuple[FastaRecord, ...],
        ]
    ] = []
    for gene, text in gene_fasta_text.items():
        if gene not in GENE_NAMES:
            raise InputStandardizationError(f"Unknown gene: {gene}")
        new_records = parse_fasta_text(text)
        digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
        configured_path = (
            project_value_to_path(configured[gene].input_file, store.project_root)
            if gene in configured and configured[gene].input_file
            else store.project_root / "input" / "raw" / f"{gene}.fasta"
        )
        existing = read_fasta(configured_path) if configured_path.is_file() else ()
        existing_by_id = {record.taxon_id: record for record in existing}
        additions: list[FastaRecord] = []
        for record in new_records:
            previous = existing_by_id.get(record.taxon_id)
            if previous is not None:
                if previous.sequence != record.sequence:
                    raise InputStandardizationError(
                        f"Local focal taxon_id has a different sequence for {gene}: "
                        f"{record.taxon_id}"
                    )
                continue
            existing_by_id[record.taxon_id] = record
            additions.append(record)
        preserved = scope.require(
            Path("input")
            / "original"
            / f"{gene}.focal_pasted.{digest[:12]}.fasta",
            purpose="local focal provenance FASTA",
        )
        if preserved.is_file() and hashlib.sha256(preserved.read_bytes()).hexdigest() != hashlib.sha256(
            (text.rstrip() + "\n").encode("utf-8")
        ).hexdigest():
            raise InputStandardizationError(f"Local focal provenance collision: {preserved}")
        prepared.append(
            (
                gene,
                text,
                digest,
                preserved,
                tuple(existing),
                tuple(additions),
                tuple(new_records),
            )
        )

    if not prepared:
        return {}

    output_paths: dict[str, tuple[Path, Path]] = {}
    for gene, _text, _digest, _preserved, _existing, _additions, _records in prepared:
        output_paths[gene] = (
            scope.require(
                f"input/raw/{gene}.fasta",
                purpose="local focal raw FASTA",
            ),
            scope.require(
                f"input/cleaned/{gene}.fasta",
                purpose="local focal clean FASTA",
            ),
        )
    provenance = scope.require(
        "input/metadata/local_focal_input.tsv",
        purpose="local focal input provenance",
    )

    pasted_records = tuple(
        record
        for _gene, _text, _digest, _preserved, _existing, _additions, records in prepared
        for record in records
    )
    focal_ids = {
        record.taxon_id
        for record in pasted_records
    }
    metadata_path = scope.require(
        store.taxon_metadata_path(),
        purpose="taxon metadata",
    )
    merged_taxa = read_taxa_tsv(metadata_path).records_by_id
    for record in pasted_records:
        previous = merged_taxa.get(record.taxon_id)
        merged_taxa[record.taxon_id] = TaxonRecord(
            taxon_id=record.taxon_id,
            display_name=previous.display_name if previous else record.display_name,
            role=previous.role if previous else "unassigned",
            focal="yes",
            notes=previous.notes if previous else "Local focal FASTA input",
        )
    for taxon_id in focal_ids:
        previous = merged_taxa.get(taxon_id)
        if previous is not None and previous.focal != "yes":
            merged_taxa[taxon_id] = TaxonRecord(
                taxon_id=previous.taxon_id,
                display_name=previous.display_name,
                role=previous.role,
                focal="yes",
                notes=previous.notes,
            )

    outputs: dict[str, Path] = {}
    provenance_rows: list[dict[str, str]] = []
    updated_gene_names: set[str] = set()
    for gene, text, digest, preserved, existing, additions, _records in prepared:
        preserved.parent.mkdir(parents=True, exist_ok=True)
        if not preserved.exists():
            preserved.write_text(text.rstrip() + "\n", encoding="utf-8")
        target, clean = output_paths[gene]
        # Focal individuals remain first for the downstream focal/reference
        # ordering, while all older records are retained.
        combined = (*additions, *existing)
        _write_fasta(target, combined, scope=scope)
        _write_fasta(clean, combined, scope=scope)
        outputs[gene] = target
        updated_gene_names.add(gene)
        for record in additions:
            provenance_rows.append(
                {
                    "gene": gene,
                    "taxon_id": record.taxon_id,
                    "input_sha256": digest,
                    "preserved_input": preserved.relative_to(store.project_root).as_posix(),
                    "standard_raw": target.relative_to(store.project_root).as_posix(),
                }
            )
    write_taxa_tsv(metadata_path, merged_taxa.values())
    provenance.parent.mkdir(parents=True, exist_ok=True)
    existing_provenance: list[dict[str, str]] = []
    if provenance.is_file():
        with provenance.open("r", encoding="utf-8", newline="") as handle:
            existing_provenance.extend(csv.DictReader(handle, delimiter="\t"))
    unique_rows: dict[tuple[str, str, str], dict[str, str]] = {}
    for row in (*existing_provenance, *provenance_rows):
        key = (row.get("gene", ""), row.get("taxon_id", ""), row.get("input_sha256", ""))
        unique_rows[key] = row
    with provenance.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = (
            "gene",
            "taxon_id",
            "input_sha256",
            "preserved_input",
            "standard_raw",
        )
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(unique_rows.values())
    store.update(
        genes=tuple(
            replace(
                gene,
                input_file=(
                    f"input/raw/{gene.gene_name}.fasta"
                    if gene.gene_name in updated_gene_names
                    else gene.input_file
                ),
            )
            for gene in project.genes
        ),
        input_sources=tuple(dict.fromkeys((*project.input_sources, "local_fasta"))),
    )
    return outputs

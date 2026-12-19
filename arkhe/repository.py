"""Project-level specimen and sequence repository.

The repository is intentionally separate from :mod:`arkhe.project`: opening a
schema-1 project never creates or migrates repository files.  Call
``bootstrap_legacy`` explicitly when legacy ``ProjectConfig.genes`` FASTA
inputs should become project-level records.

Repository revisions are immutable.  Sequence payloads are addressed by the
SHA-256 digest of their canonical sequence bytes, while ``sequence_id`` and
``specimen_id`` remain independent scientific identities.  Consequently two
specimens may legitimately refer to the same payload object without being
collapsed into one observation.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import tempfile
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .analysis import (
    REPOSITORY_SCHEMA_VERSION,
    DatasetSnapshot,
    RepositoryReference,
    SequenceRecord,
    SpecimenRecord,
)
from .project import (
    ProjectConfig,
    ProjectSchemaError,
    ProjectStore,
    canonical_json_bytes,
    path_to_project_value,
    read_json_object,
    validate_project_root,
    write_json_atomic,
)


REPOSITORY_DIRECTORY_NAME = "repository"
REPOSITORY_POINTER_FILE_NAME = "current.json"
REPOSITORY_REVISION_RE = re.compile(r"^repo_[0-9a-f]{64}$")
DNA_SYMBOLS = frozenset("ACGTURYSWKMBDHVN?-")


class RepositoryError(RuntimeError):
    """Base class for repository operations."""


class RepositoryNotInitializedError(RepositoryError):
    """Raised when an operation needs an explicitly initialized repository."""


class RepositoryIntegrityError(RepositoryError):
    """Raised when immutable repository or snapshot data no longer verifies."""


class RepositorySelectionError(RepositoryError):
    """Raised when dataset selection rules cannot produce a valid snapshot."""


class RepositoryWriteConflictError(RepositoryError):
    """Raised when a repository revision changed during an update."""


@dataclass(frozen=True)
class MaterializedDataset:
    """Files published for one analysis-local DatasetSnapshot."""

    dataset_id: str
    dataset_hash: str
    input_dir: Path
    marker_files: dict[str, Path]
    file_hashes: dict[str, str]
    manifest_path: Path


@dataclass(frozen=True)
class _LegacyFastaRecord:
    taxon_id: str
    original_header: str
    sequence: str


def _sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _canonical_sequence(sequence: str) -> str:
    value = "".join(str(sequence).split()).upper().replace("U", "T")
    if not value:
        raise RepositoryError("Sequence cannot be empty")
    illegal = sorted(set(value) - DNA_SYMBOLS)
    if illegal:
        raise RepositoryError(
            "Sequence contains unsupported DNA symbols: " + "".join(illegal)
        )
    return value


def _legacy_taxon_id(header: str) -> str:
    """Match Arkhe's legacy header normalization without inferring identity."""
    first = header.split()[0] if header.split() else ""
    value = re.sub(r"[^A-Za-z0-9]+", "_", first).strip("_")
    if not value:
        raise RepositoryError(
            f"FASTA header has no usable legacy taxon label: {header!r}"
        )
    if not value[0].isalpha():
        value = "Taxon_" + value
    return value


def _parse_legacy_fasta(path: Path) -> tuple[_LegacyFastaRecord, ...]:
    """Parse legacy FASTA while preserving repeated taxon labels as specimens."""
    try:
        text = path.read_text(encoding="utf-8-sig")
    except OSError as error:
        raise RepositoryError(f"Could not read legacy FASTA: {path}") from error
    result: list[_LegacyFastaRecord] = []
    header: str | None = None
    sequence_lines: list[str] = []

    def finish() -> None:
        if header is None:
            return
        result.append(
            _LegacyFastaRecord(
                taxon_id=_legacy_taxon_id(header),
                original_header=header,
                sequence=_canonical_sequence("".join(sequence_lines)),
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
                raise RepositoryError(f"FASTA contains an empty header: {path}")
            sequence_lines = []
        elif header is None:
            raise RepositoryError(
                f"Sequence text appears before the first FASTA header: {path}"
            )
        else:
            sequence_lines.append(line)
    finish()
    if not result:
        raise RepositoryError(f"No FASTA records found: {path}")
    return tuple(result)


def _unique_by_id(
    records: Iterable[SpecimenRecord] | Iterable[SequenceRecord],
    *,
    attribute: str,
) -> dict[str, SpecimenRecord] | dict[str, SequenceRecord]:
    result: dict[str, Any] = {}
    for record in records:
        identifier = str(getattr(record, attribute))
        previous = result.get(identifier)
        if previous is not None and previous != record:
            raise RepositoryError(f"Conflicting repository record: {identifier}")
        result[identifier] = record
    return result


class SequenceRepository:
    """Manage immutable project-level repository revisions."""

    def __init__(self, project_root: str | Path):
        self.project_root = validate_project_root(project_root)
        self.repository_root = self.project_root / REPOSITORY_DIRECTORY_NAME
        self.objects_root = self.repository_root / "objects" / "sha256"
        self.revisions_root = self.repository_root / "revisions"
        self.pointer_path = (
            self.repository_root / REPOSITORY_POINTER_FILE_NAME
        )

    def _local_path(
        self,
        value: str | Path,
        *,
        field_name: str,
    ) -> Path:
        candidate = Path(value).expanduser()
        if not candidate.is_absolute():
            candidate = self.project_root / candidate
        resolved = candidate.resolve(strict=False)
        try:
            relative = resolved.relative_to(self.project_root)
        except ValueError as error:
            raise RepositoryIntegrityError(
                f"{field_name} escapes the project root: {resolved}"
            ) from error

        # Inspect the original spelling before resolution removes symlink
        # components. Stop at the established project root so system aliases
        # such as macOS /var -> /private/var remain usable.
        current = candidate
        while current.resolve(strict=False) != self.project_root:
            if current.is_symlink():
                raise RepositoryIntegrityError(
                    f"{field_name} uses a symlink: {current}"
                )
            if current.parent == current:
                break
            current = current.parent
        return resolved

    def _relative(self, path: Path) -> str:
        safe = self._local_path(path, field_name="repository path")
        return safe.relative_to(self.project_root).as_posix()

    @property
    def initialized(self) -> bool:
        return self.pointer_path.is_file() and not self.pointer_path.is_symlink()

    def _object_relative_path(self, digest: str) -> str:
        return (
            Path(REPOSITORY_DIRECTORY_NAME)
            / "objects"
            / "sha256"
            / digest[:2]
            / f"{digest}.seq"
        ).as_posix()

    def _object_path(self, digest: str) -> Path:
        if not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise RepositoryIntegrityError(
                f"Invalid sequence payload digest: {digest}"
            )
        return self._local_path(
            self._object_relative_path(digest),
            field_name="sequence payload",
        )

    def _write_object(self, sequence: str) -> tuple[str, str]:
        payload = _canonical_sequence(sequence).encode("ascii")
        digest = _sha256_bytes(payload)
        path = self._object_path(digest)
        if path.is_file():
            if path.is_symlink() or path.read_bytes() != payload:
                raise RepositoryIntegrityError(
                    f"Content-addressed object mismatch: {path}"
                )
            return digest, self._relative(path)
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
        return digest, self._relative(path)

    @staticmethod
    def _index_documents(
        specimens: Mapping[str, SpecimenRecord],
        sequences: Mapping[str, SequenceRecord],
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        specimen_document = {
            "schema_version": REPOSITORY_SCHEMA_VERSION,
            "record_type": "specimen",
            "records": [
                specimens[key].to_dict() for key in sorted(specimens)
            ],
        }
        sequence_document = {
            "schema_version": REPOSITORY_SCHEMA_VERSION,
            "record_type": "sequence",
            "records": [
                sequences[key].to_dict() for key in sorted(sequences)
            ],
        }
        return specimen_document, sequence_document

    @classmethod
    def _revision_id(
        cls,
        specimens: Mapping[str, SpecimenRecord],
        sequences: Mapping[str, SequenceRecord],
    ) -> str:
        specimen_document, sequence_document = cls._index_documents(
            specimens,
            sequences,
        )
        digest = _sha256_bytes(
            canonical_json_bytes(
                {
                    "specimens": specimen_document,
                    "sequences": sequence_document,
                }
            )
        )
        return f"repo_{digest}"

    def _validate_records(
        self,
        specimens: Mapping[str, SpecimenRecord],
        sequences: Mapping[str, SequenceRecord],
        *,
        verify_payloads: bool,
    ) -> None:
        for identifier, record in specimens.items():
            if identifier != record.specimen_id:
                raise RepositoryIntegrityError(
                    f"Specimen index key mismatch: {identifier}"
                )
        for identifier, record in sequences.items():
            if identifier != record.sequence_id:
                raise RepositoryIntegrityError(
                    f"Sequence index key mismatch: {identifier}"
                )
            specimen = (
                specimens.get(record.specimen_id)
                if record.specimen_id is not None
                else None
            )
            if record.specimen_id is not None and specimen is None:
                raise RepositoryIntegrityError(
                    f"Sequence references unknown specimen: {identifier}"
                )
            if (
                specimen is not None
                and specimen.taxon_id is not None
                and record.taxon_id is not None
                and specimen.taxon_id != record.taxon_id
            ):
                raise RepositoryIntegrityError(
                    f"Sequence/specimen taxon conflict: {identifier}"
                )
            expected_path = self._object_relative_path(record.sequence_hash)
            if record.payload_path != expected_path:
                raise RepositoryIntegrityError(
                    f"Non-canonical payload path for {identifier}"
                )
            if verify_payloads:
                payload_path = self._local_path(
                    record.payload_path,
                    field_name=f"payload_path[{identifier}]",
                )
                if not payload_path.is_file() or payload_path.is_symlink():
                    raise RepositoryIntegrityError(
                        f"Sequence payload is missing or unsafe: {identifier}"
                    )
                payload = payload_path.read_bytes()
                if _sha256_bytes(payload) != record.sequence_hash:
                    raise RepositoryIntegrityError(
                        f"Sequence payload hash mismatch: {identifier}"
                    )
                try:
                    sequence = payload.decode("ascii")
                except UnicodeDecodeError as error:
                    raise RepositoryIntegrityError(
                        f"Sequence payload is not ASCII: {identifier}"
                    ) from error
                if _canonical_sequence(sequence) != sequence:
                    raise RepositoryIntegrityError(
                        f"Sequence payload is not canonical: {identifier}"
                    )
                if len(sequence) != record.length:
                    raise RepositoryIntegrityError(
                        f"Sequence payload length mismatch: {identifier}"
                    )

    def _write_revision(
        self,
        specimens: Mapping[str, SpecimenRecord],
        sequences: Mapping[str, SequenceRecord],
        *,
        expected_revision: str | None,
    ) -> RepositoryReference:
        self._validate_records(specimens, sequences, verify_payloads=True)
        current_revision = (
            self.load_reference().revision if self.initialized else None
        )
        if current_revision != expected_revision:
            raise RepositoryWriteConflictError(
                "Repository revision changed during update"
            )

        revision = self._revision_id(specimens, sequences)
        revision_dir = self._local_path(
            self.revisions_root / revision,
            field_name="repository revision directory",
        )
        specimen_path = revision_dir / "specimens.json"
        sequence_path = revision_dir / "sequences.json"
        reference_path = revision_dir / "reference.json"
        specimen_document, sequence_document = self._index_documents(
            specimens,
            sequences,
        )
        revision_dir.mkdir(parents=True, exist_ok=True)

        for path, document in (
            (specimen_path, specimen_document),
            (sequence_path, sequence_document),
        ):
            if path.exists():
                try:
                    existing = read_json_object(path)
                except (OSError, ProjectSchemaError) as error:
                    raise RepositoryIntegrityError(
                        f"Could not verify existing repository index: {path}"
                    ) from error
                if existing != document:
                    raise RepositoryIntegrityError(
                        f"Immutable repository index changed: {path}"
                    )
            else:
                write_json_atomic(path, document)

        reference = RepositoryReference(
            schema_version=REPOSITORY_SCHEMA_VERSION,
            revision=revision,
            specimen_index=self._relative(specimen_path),
            sequence_index=self._relative(sequence_path),
            objects_dir=self._relative(self.objects_root),
            specimen_index_hash=_sha256_file(specimen_path),
            sequence_index_hash=_sha256_file(sequence_path),
        )
        if reference_path.exists():
            if read_json_object(reference_path) != reference.to_dict():
                raise RepositoryIntegrityError(
                    f"Immutable repository reference changed: {reference_path}"
                )
        else:
            write_json_atomic(reference_path, reference.to_dict())
        write_json_atomic(self.pointer_path, reference.to_dict())
        return reference

    def initialize(self) -> RepositoryReference:
        """Explicitly create an empty project repository."""
        if self.initialized:
            return self.load_reference()
        return self._write_revision({}, {}, expected_revision=None)

    def _reference_for_revision(self, revision: str) -> RepositoryReference:
        if not REPOSITORY_REVISION_RE.fullmatch(str(revision)):
            raise RepositoryIntegrityError(
                f"Invalid repository revision: {revision}"
            )
        path = self._local_path(
            self.revisions_root / revision / "reference.json",
            field_name="repository revision reference",
        )
        try:
            reference = RepositoryReference.from_dict(read_json_object(path))
        except (FileNotFoundError, OSError, ProjectSchemaError, ValueError) as error:
            raise RepositoryIntegrityError(
                f"Could not read repository revision: {revision}"
            ) from error
        if reference.revision != revision:
            raise RepositoryIntegrityError(
                f"Repository revision reference mismatch: {revision}"
            )
        return reference

    def _verify_reference(self, reference: RepositoryReference) -> None:
        specimen_path = self._local_path(
            reference.specimen_index,
            field_name="specimen_index",
        )
        sequence_path = self._local_path(
            reference.sequence_index,
            field_name="sequence_index",
        )
        objects_dir = self._local_path(
            reference.objects_dir,
            field_name="objects_dir",
        )
        expected_prefix = self._local_path(
            self.revisions_root / reference.revision,
            field_name="repository revision directory",
        )
        for path in (specimen_path, sequence_path):
            try:
                path.relative_to(expected_prefix)
            except ValueError as error:
                raise RepositoryIntegrityError(
                    f"Repository index is outside its revision: {path}"
                ) from error
        if objects_dir != self._local_path(
            self.objects_root,
            field_name="objects_dir",
        ):
            raise RepositoryIntegrityError(
                "Repository reference points to an unexpected objects directory"
            )
        if (
            not specimen_path.is_file()
            or _sha256_file(specimen_path) != reference.specimen_index_hash
        ):
            raise RepositoryIntegrityError(
                f"Specimen index hash mismatch: {specimen_path}"
            )
        if (
            not sequence_path.is_file()
            or _sha256_file(sequence_path) != reference.sequence_index_hash
        ):
            raise RepositoryIntegrityError(
                f"Sequence index hash mismatch: {sequence_path}"
            )

    def load_reference(self) -> RepositoryReference:
        if not self.initialized:
            raise RepositoryNotInitializedError(
                f"Sequence repository is not initialized: {self.repository_root}"
            )
        try:
            pointer = RepositoryReference.from_dict(
                read_json_object(
                    self._local_path(
                        self.pointer_path,
                        field_name="repository pointer",
                    )
                )
            )
        except (OSError, ProjectSchemaError, ValueError) as error:
            raise RepositoryIntegrityError(
                f"Could not read repository pointer: {self.pointer_path}"
            ) from error
        revision_reference = self._reference_for_revision(pointer.revision)
        if pointer != revision_reference:
            raise RepositoryIntegrityError(
                "Repository pointer does not match the immutable revision"
            )
        self._verify_reference(pointer)
        return pointer

    def _load_index(
        self,
        path: Path,
        *,
        record_type: str,
    ) -> list[Mapping[str, Any]]:
        try:
            value = read_json_object(path)
        except (OSError, ProjectSchemaError) as error:
            raise RepositoryIntegrityError(
                f"Could not read repository index: {path}"
            ) from error
        if (
            value.get("schema_version") != REPOSITORY_SCHEMA_VERSION
            or value.get("record_type") != record_type
            or not isinstance(value.get("records"), list)
        ):
            raise RepositoryIntegrityError(
                f"Invalid {record_type} repository index: {path}"
            )
        records = value["records"]
        if not all(isinstance(item, Mapping) for item in records):
            raise RepositoryIntegrityError(
                f"Invalid record in {record_type} repository index: {path}"
            )
        return records

    def load_records(
        self,
        revision: str | None = None,
        *,
        verify_payloads: bool = True,
    ) -> tuple[tuple[SpecimenRecord, ...], tuple[SequenceRecord, ...]]:
        reference = (
            self._reference_for_revision(revision)
            if revision is not None
            else self.load_reference()
        )
        self._verify_reference(reference)
        specimen_path = self._local_path(
            reference.specimen_index,
            field_name="specimen_index",
        )
        sequence_path = self._local_path(
            reference.sequence_index,
            field_name="sequence_index",
        )
        try:
            specimens = tuple(
                SpecimenRecord.from_dict(item)
                for item in self._load_index(
                    specimen_path,
                    record_type="specimen",
                )
            )
            sequences = tuple(
                SequenceRecord.from_dict(item)
                for item in self._load_index(
                    sequence_path,
                    record_type="sequence",
                )
            )
        except (ProjectSchemaError, ValueError) as error:
            raise RepositoryIntegrityError(
                f"Invalid repository records in revision {reference.revision}"
            ) from error
        specimen_map = _unique_by_id(specimens, attribute="specimen_id")
        sequence_map = _unique_by_id(sequences, attribute="sequence_id")
        self._validate_records(
            specimen_map,
            sequence_map,
            verify_payloads=verify_payloads,
        )
        expected_revision = self._revision_id(specimen_map, sequence_map)
        if expected_revision != reference.revision:
            raise RepositoryIntegrityError(
                f"Repository revision content mismatch: {reference.revision}"
            )
        return (
            tuple(specimen_map[key] for key in sorted(specimen_map)),
            tuple(sequence_map[key] for key in sorted(sequence_map)),
        )

    def add_specimen(self, record: SpecimenRecord) -> RepositoryReference:
        """Add one specimen without altering an existing identity."""
        reference = self.initialize()
        specimens, sequences = self.load_records(reference.revision)
        specimen_map = dict(
            _unique_by_id(specimens, attribute="specimen_id")
        )
        previous = specimen_map.get(record.specimen_id)
        if previous is not None and previous != record:
            raise RepositoryError(
                f"Conflicting specimen_id: {record.specimen_id}"
            )
        specimen_map[record.specimen_id] = record
        sequence_map = dict(
            _unique_by_id(sequences, attribute="sequence_id")
        )
        return self._write_revision(
            specimen_map,
            sequence_map,
            expected_revision=reference.revision,
        )

    def add_sequence(
        self,
        *,
        marker: str,
        sequence: str,
        specimen_id: str | None = None,
        taxon_id: str | None = None,
        sequence_id: str | None = None,
        accession: str = "",
        source_uri: str = "",
        source_path: str = "",
        original_header: str = "",
        source_file_hash: str = "",
        provenance: Mapping[str, Any] | None = None,
        identity_status: str = "provisional",
    ) -> SequenceRecord:
        """Store one sequence observation and publish a new revision."""
        reference = self.initialize()
        specimens, sequences = self.load_records(reference.revision)
        specimen_map = dict(
            _unique_by_id(specimens, attribute="specimen_id")
        )
        if specimen_id is not None and specimen_id not in specimen_map:
            raise RepositoryError(f"Unknown specimen_id: {specimen_id}")
        canonical = _canonical_sequence(sequence)
        digest, payload_path = self._write_object(canonical)
        record = SequenceRecord(
            sequence_id=sequence_id or "arkheseq_" + uuid.uuid4().hex,
            specimen_id=specimen_id,
            taxon_id=taxon_id,
            marker=str(marker).strip(),
            sequence_hash=digest,
            payload_path=payload_path,
            length=len(canonical),
            accession=accession,
            source_uri=source_uri,
            source_path=source_path,
            original_header=original_header,
            source_file_hash=source_file_hash,
            provenance=dict(provenance or {}),
            identity_status=identity_status,
        )
        sequence_map = dict(
            _unique_by_id(sequences, attribute="sequence_id")
        )
        previous = sequence_map.get(record.sequence_id)
        if previous is not None and previous != record:
            raise RepositoryError(
                f"Conflicting sequence_id: {record.sequence_id}"
            )
        sequence_map[record.sequence_id] = record
        self._write_revision(
            specimen_map,
            sequence_map,
            expected_revision=reference.revision,
        )
        return record

    def bootstrap_legacy(
        self,
        project: ProjectConfig | None = None,
    ) -> RepositoryReference:
        """Explicitly import ``ProjectConfig.genes`` without guessing vouchers.

        Each legacy FASTA record receives its own unresolved specimen identity,
        including records with the same taxon label in different markers.
        Repeating the operation is idempotent once a repository exists.
        """
        if self.initialized:
            return self.load_reference()
        config = project or ProjectStore(self.project_root).load()
        if config.project_id != ProjectStore(self.project_root).load().project_id:
            raise RepositoryError(
                "ProjectConfig does not belong to this project root"
            )

        parsed_sources: list[
            tuple[str, Path, str, tuple[_LegacyFastaRecord, ...]]
        ] = []
        for gene in config.genes:
            source = Path(gene.input_file).expanduser()
            if not source.is_absolute():
                source = self.project_root / source
            source = source.resolve()
            if not source.is_file():
                raise RepositoryError(
                    f"Legacy gene FASTA does not exist: {gene.gene_name}: {source}"
                )
            source_hash = _sha256_file(source)
            parsed_sources.append(
                (
                    gene.gene_name,
                    source,
                    source_hash,
                    _parse_legacy_fasta(source),
                )
            )

        specimens: dict[str, SpecimenRecord] = {}
        sequences: dict[str, SequenceRecord] = {}
        payloads: dict[str, str] = {}
        for marker, source, source_hash, records in parsed_sources:
            for index, record in enumerate(records, start=1):
                identity_basis = (
                    f"{config.project_id}\0{marker}\0{source_hash}\0"
                    f"{index}\0{record.original_header}"
                ).encode("utf-8")
                identity_digest = _sha256_bytes(identity_basis)
                specimen_id = "legacysp_" + identity_digest[:32]
                sequence_hash = _sha256_bytes(record.sequence.encode("ascii"))
                sequence_basis = (
                    f"{specimen_id}\0{marker}\0{sequence_hash}"
                ).encode("utf-8")
                sequence_id = "legacyseq_" + _sha256_bytes(sequence_basis)[:32]
                specimens[specimen_id] = SpecimenRecord(
                    specimen_id=specimen_id,
                    taxon_id=record.taxon_id,
                    display_name=record.original_header,
                    voucher="",
                    collection_metadata={
                        "legacy_marker": marker,
                        "legacy_record_index": index,
                    },
                    source="ProjectConfig.genes",
                    identity_status="legacy_unresolved",
                )
                payload_path = self._object_relative_path(sequence_hash)
                sequences[sequence_id] = SequenceRecord(
                    sequence_id=sequence_id,
                    specimen_id=specimen_id,
                    taxon_id=record.taxon_id,
                    marker=marker,
                    sequence_hash=sequence_hash,
                    payload_path=payload_path,
                    length=len(record.sequence),
                    source_path=path_to_project_value(
                        source,
                        self.project_root,
                    ),
                    original_header=record.original_header,
                    source_file_hash=source_hash,
                    provenance={
                        "import_mode": "legacy_project_genes",
                        "identity_interpretation": (
                            "header_taxon_only_no_voucher_inference"
                        ),
                        "legacy_record_index": index,
                    },
                    identity_status="legacy_unresolved",
                )
                payloads[sequence_hash] = record.sequence

        # Parsing and record validation complete before the first repository
        # write.  Immutable objects may remain as harmless recoverable orphans
        # only if the process is interrupted during publication.
        self._validate_records(specimens, sequences, verify_payloads=False)
        for digest, sequence in sorted(payloads.items()):
            written_digest, _ = self._write_object(sequence)
            if written_digest != digest:
                raise RepositoryIntegrityError(
                    f"Legacy payload digest changed during import: {digest}"
                )
        return self._write_revision(
            specimens,
            sequences,
            expected_revision=None,
        )

    def bootstrap_project(
        self,
        project: ProjectConfig | None = None,
    ) -> RepositoryReference:
        """Explicitly import project genes into the analysis-first repository.

        This is the user-facing analysis-first name for ``bootstrap_legacy``.
        The implementation deliberately retains legacy-safe identity semantics:
        importing a ProjectConfig never guesses voucher or cross-marker
        specimen linkage.
        """
        return self.bootstrap_legacy(project)

    def create_snapshot(
        self,
        *,
        analysis_id: str,
        project_id: str | None = None,
        markers: Iterable[str] | None = None,
        taxon_ids: Iterable[str] | None = None,
        sequence_ids: Iterable[str] | None = None,
        excluded_sequence_ids: Mapping[str, str] | Iterable[str] | None = None,
        selection_rules: Mapping[str, Any] | None = None,
        dataset_id: str | None = None,
    ) -> DatasetSnapshot:
        """Select one immutable analysis dataset from the current revision."""
        reference = self.load_reference()
        specimens, sequences = self.load_records(reference.revision)
        specimen_map = {record.specimen_id: record for record in specimens}
        sequence_map = {record.sequence_id: record for record in sequences}

        marker_filter = (
            None
            if markers is None
            else tuple(dict.fromkeys(str(item).strip() for item in markers))
        )
        taxon_filter = (
            None
            if taxon_ids is None
            else tuple(dict.fromkeys(str(item).strip() for item in taxon_ids))
        )
        sequence_filter = (
            None
            if sequence_ids is None
            else tuple(dict.fromkeys(str(item).strip() for item in sequence_ids))
        )
        if any(not item for values in (marker_filter, taxon_filter, sequence_filter)
               if values is not None for item in values):
            raise RepositorySelectionError(
                "Selection rules cannot contain empty values"
            )
        if sequence_filter is not None:
            unknown = set(sequence_filter) - set(sequence_map)
            if unknown:
                raise RepositorySelectionError(
                    "Unknown selected sequence IDs: " + ", ".join(sorted(unknown))
                )
        if isinstance(excluded_sequence_ids, Mapping):
            explicit_exclusions = {
                str(key).strip(): str(reason).strip()
                for key, reason in excluded_sequence_ids.items()
            }
        else:
            explicit_exclusions = {
                str(key).strip(): "explicitly_excluded"
                for key in (excluded_sequence_ids or ())
            }
        if any(not key or not reason for key, reason in explicit_exclusions.items()):
            raise RepositorySelectionError(
                "Explicit exclusions require non-empty sequence IDs and reasons"
            )
        unknown_exclusions = set(explicit_exclusions) - set(sequence_map)
        if unknown_exclusions:
            raise RepositorySelectionError(
                "Unknown excluded sequence IDs: "
                + ", ".join(sorted(unknown_exclusions))
            )

        marker_keys = (
            {item.casefold() for item in marker_filter}
            if marker_filter is not None
            else None
        )
        taxon_keys = set(taxon_filter) if taxon_filter is not None else None
        sequence_keys = (
            set(sequence_filter) if sequence_filter is not None else None
        )
        included: list[SequenceRecord] = []
        excluded: list[SequenceRecord] = []
        reasons: dict[str, str] = {}
        for record in sorted(sequences, key=lambda item: item.sequence_id):
            record_reasons: list[str] = []
            explicit_reason = explicit_exclusions.get(record.sequence_id)
            if explicit_reason:
                record_reasons.append(explicit_reason)
            if marker_keys is not None and record.marker.casefold() not in marker_keys:
                record_reasons.append("marker_not_selected")
            if taxon_keys is not None and record.taxon_id not in taxon_keys:
                record_reasons.append("taxon_not_selected")
            if sequence_keys is not None and record.sequence_id not in sequence_keys:
                record_reasons.append("sequence_not_selected")
            if record_reasons:
                excluded.append(record)
                reasons[record.sequence_id] = ";".join(
                    dict.fromkeys(record_reasons)
                )
            else:
                included.append(record)
        if not included:
            raise RepositorySelectionError(
                "Dataset selection produced no included sequences"
            )

        included_specimens = {
            record.specimen_id
            for record in included
            if record.specimen_id is not None
        }
        included_taxa = {
            record.taxon_id for record in included if record.taxon_id is not None
        }
        excluded_specimen_reasons: dict[str, str] = {}
        excluded_taxon_reasons: dict[str, str] = {}
        for record in excluded:
            reason = reasons[record.sequence_id]
            if (
                record.specimen_id is not None
                and record.specimen_id not in included_specimens
            ):
                excluded_specimen_reasons.setdefault(record.specimen_id, reason)
            if record.taxon_id is not None and record.taxon_id not in included_taxa:
                excluded_taxon_reasons.setdefault(record.taxon_id, reason)

        stored_rules = dict(selection_rules or {})
        roles_by_taxon = stored_rules.get("role_assignments_by_taxon", {})
        if not isinstance(roles_by_taxon, Mapping):
            raise RepositorySelectionError(
                "role_assignments_by_taxon must be an object"
            )
        derived_roles = {
            record.sequence_id: str(roles_by_taxon[record.taxon_id])
            for record in included
            if record.taxon_id in roles_by_taxon
            and str(roles_by_taxon[record.taxon_id]).strip()
        }
        supplied_roles = stored_rules.get("role_assignments")
        if supplied_roles is not None:
            if not isinstance(supplied_roles, Mapping):
                raise RepositorySelectionError(
                    "role_assignments must be an object"
                )
            normalized_roles = {
                str(key): str(value)
                for key, value in supplied_roles.items()
                if str(key) in {record.sequence_id for record in included}
            }
            if derived_roles and normalized_roles != derived_roles:
                raise RepositorySelectionError(
                    "role_assignments conflicts with role_assignments_by_taxon"
                )
            derived_roles = normalized_roles
        stored_rules["role_assignments"] = dict(sorted(derived_roles.items()))
        protected_rules = {
            "markers": list(marker_filter) if marker_filter is not None else None,
            "taxon_ids": list(taxon_filter) if taxon_filter is not None else None,
            "sequence_ids": (
                list(sequence_filter) if sequence_filter is not None else None
            ),
            "explicit_exclusions": dict(sorted(explicit_exclusions.items())),
            "repository_revision": reference.revision,
        }
        for key, value in protected_rules.items():
            if key in stored_rules and stored_rules[key] != value:
                raise RepositorySelectionError(
                    f"selection_rules conflicts with resolved rule {key!r}"
                )
            stored_rules[key] = value

        resolved_project_id = (
            project_id or ProjectStore(self.project_root).load().project_id
        )
        return DatasetSnapshot.create(
            analysis_id=analysis_id,
            project_id=resolved_project_id,
            included_sequence_ids=tuple(
                record.sequence_id for record in included
            ),
            excluded_sequence_ids=tuple(
                record.sequence_id for record in excluded
            ),
            exclusion_reasons=reasons,
            selection_rules=stored_rules,
            input_hashes={
                record.sequence_id: record.sequence_hash for record in included
            },
            payload_references={
                record.sequence_id: record.payload_path for record in included
            },
            markers=tuple(
                sorted({record.marker for record in included}, key=str.casefold)
            ),
            specimen_ids=tuple(sorted(included_specimens)),
            taxon_ids=tuple(sorted(included_taxa)),
            repository_revision=reference.revision,
            metadata_fingerprints={
                "specimen_index": reference.specimen_index_hash,
                "sequence_index": reference.sequence_index_hash,
            },
            excluded_specimen_ids=excluded_specimen_reasons,
            excluded_taxon_ids=excluded_taxon_reasons,
            dataset_id=dataset_id,
        )

    def verify_snapshot(
        self,
        snapshot: DatasetSnapshot,
    ) -> tuple[SequenceRecord, ...]:
        """Verify snapshot lineage and return its selected repository records."""
        project = ProjectStore(self.project_root).load()
        if snapshot.project_id != project.project_id:
            raise RepositoryIntegrityError(
                "DatasetSnapshot belongs to a different project"
            )
        specimens, sequences = self.load_records(snapshot.repository_revision)
        del specimens
        sequence_map = {record.sequence_id: record for record in sequences}
        unknown = set(snapshot.included_sequence_ids) - set(sequence_map)
        if unknown:
            raise RepositoryIntegrityError(
                "DatasetSnapshot references unknown sequences: "
                + ", ".join(sorted(unknown))
            )
        selected: list[SequenceRecord] = []
        for sequence_id in snapshot.included_sequence_ids:
            record = sequence_map[sequence_id]
            if snapshot.input_hashes.get(sequence_id) != record.sequence_hash:
                raise RepositoryIntegrityError(
                    f"DatasetSnapshot input hash mismatch: {sequence_id}"
                )
            if snapshot.payload_references.get(sequence_id) != record.payload_path:
                raise RepositoryIntegrityError(
                    f"DatasetSnapshot payload reference mismatch: {sequence_id}"
                )
            selected.append(record)
        if set(snapshot.markers) != {record.marker for record in selected}:
            raise RepositoryIntegrityError(
                "DatasetSnapshot marker set does not match selected sequences"
            )
        return tuple(selected)

    @staticmethod
    def _marker_file_name(marker: str) -> str:
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", marker).strip("._")
        if not safe:
            safe = "marker_" + _sha256_bytes(marker.encode("utf-8"))[:12]
        return f"{safe}.fasta"

    def _materialization_plan(
        self,
        snapshot: DatasetSnapshot,
        selected: Sequence[SequenceRecord],
    ) -> dict[str, tuple[bytes, dict[str, Any]]]:
        """Derive expected FASTA bytes and identity from verified repository data.

        Neither an editable materialization manifest nor its claimed hashes
        are authoritative for the sequences in a frozen DatasetSnapshot.
        """
        header_mode = str(
            snapshot.selection_rules.get("materialized_header_mode", "sequence_id")
        )
        if header_mode not in {"sequence_id", "specimen_id", "taxon_id"}:
            raise RepositorySelectionError(
                "materialized_header_mode must be sequence_id, specimen_id, or taxon_id"
            )
        record_order = snapshot.selection_rules.get("materialized_record_order", "sequence_id")
        if not isinstance(record_order, str) or record_order not in {
            "sequence_id", "header_then_sequence_id", "taxon_then_sequence_hash"
        }:
            raise RepositorySelectionError(
                f"Unsupported materialized_record_order: {record_order!r}"
            )
        if record_order == "taxon_then_sequence_hash" and header_mode != "sequence_id":
            raise RepositorySelectionError("COI ordering requires sequence ID headers")
        if record_order == "header_then_sequence_id" and header_mode != "taxon_id":
            raise RepositorySelectionError(
                "header_then_sequence_id ordering requires taxon_id materialized headers"
            )
        grouped: dict[str, list[SequenceRecord]] = {}
        for record in selected:
            grouped.setdefault(record.marker, []).append(record)
        plan: dict[str, tuple[bytes, dict[str, Any]]] = {}
        used_names: set[str] = set()
        for marker in sorted(grouped, key=str.casefold):
            filename = self._marker_file_name(marker)
            if filename.casefold() in used_names:
                raise RepositoryError(f"Marker names collide as filenames: {marker}")
            used_names.add(filename.casefold())
            # Retain exact historical ordering unless the snapshot explicitly opts in.
            # COI keeps individual IDs as headers, even for identical sequences.
            def order_key(item: SequenceRecord) -> tuple[str, ...]:
                taxon = str(item.taxon_id or "").strip()
                if record_order == "taxon_then_sequence_hash":
                    return taxon, item.sequence_hash, item.sequence_id
                if record_order == "header_then_sequence_id":
                    return taxon, item.sequence_id
                return (item.sequence_id,)

            records = sorted(grouped[marker], key=order_key)
            lines: list[str] = []
            header_map: dict[str, str] = {}
            for record in records:
                header = getattr(record, header_mode)
                if header is None or not str(header).strip():
                    raise RepositorySelectionError(
                        f"{header_mode} is missing for {record.sequence_id}"
                    )
                selected_header = str(header).strip()
                if selected_header in header_map:
                    raise RepositorySelectionError(
                        f"Marker {marker} has multiple sequences for "
                        f"{header_mode} {selected_header}; resolve the "
                        "DatasetSnapshot selection explicitly"
                    )
                header_map[selected_header] = record.sequence_id
                payload_path = self._local_path(
                    record.payload_path,
                    field_name=f"payload_path[{record.sequence_id}]",
                )
                payload = payload_path.read_bytes()
                if _sha256_bytes(payload) != record.sequence_hash:
                    raise RepositoryIntegrityError(
                        f"Sequence payload hash mismatch: {record.sequence_id}"
                    )
                lines.extend((f">{selected_header}", payload.decode("ascii")))
            content = ("\n".join(lines) + "\n").encode("ascii")
            plan[marker] = (content, {
                "path": filename,
                "sha256": _sha256_bytes(content),
                "sequence_ids": [record.sequence_id for record in records],
                "header_mode": header_mode,
                "header_to_sequence_id": header_map,
            })
        return plan

    def _materialized_from_manifest(
        self,
        snapshot: DatasetSnapshot,
        input_dir: Path,
        *,
        plan: Mapping[str, tuple[bytes, Mapping[str, Any]]] | None = None,
    ) -> MaterializedDataset | None:
        manifest_path = input_dir / "materialization_manifest.json"
        if not manifest_path.is_file() or manifest_path.is_symlink():
            return None
        try:
            manifest = read_json_object(manifest_path)
        except (OSError, ProjectSchemaError) as error:
            raise RepositoryIntegrityError(
                f"Could not verify materialization manifest: {manifest_path}"
            ) from error
        if (
            manifest.get("dataset_id") != snapshot.dataset_id
            or manifest.get("dataset_hash") != snapshot.dataset_hash
        ):
            return None
        expected_identity = {
            "schema_version": 1,
            "analysis_id": snapshot.analysis_id,
            "project_id": snapshot.project_id,
            "repository_revision": snapshot.repository_revision,
        }
        for key, expected in expected_identity.items():
            if manifest.get(key) != expected:
                raise RepositoryIntegrityError(
                    f"Materialization manifest {key} does not match DatasetSnapshot"
                )
        raw_files = manifest.get("marker_files")
        if not isinstance(raw_files, Mapping):
            raise RepositoryIntegrityError(
                "Materialization manifest marker_files must be an object"
            )
        if plan is None:
            plan = self._materialization_plan(snapshot, self.verify_snapshot(snapshot))
        if set(raw_files) != set(plan) or set(raw_files) != set(snapshot.markers):
            raise RepositoryIntegrityError(
                "Materialization manifest marker set does not match DatasetSnapshot"
            )
        marker_files: dict[str, Path] = {}
        file_hashes: dict[str, str] = {}
        for marker, value in raw_files.items():
            if not isinstance(value, Mapping):
                raise RepositoryIntegrityError(
                    f"Invalid materialized marker entry: {marker}"
                )
            _content, expected_entry = plan[marker]
            for key, expected in expected_entry.items():
                if value.get(key) != expected:
                    raise RepositoryIntegrityError(
                        f"Materialized marker {marker} {key} does not match "
                        "the frozen repository sequences"
                    )
            relative = str(value.get("path") or "")
            expected_hash = str(value.get("sha256") or "")
            path = self._local_path(
                input_dir / relative,
                field_name=f"materialized marker {marker}",
            )
            try:
                path.relative_to(input_dir)
            except ValueError as error:
                raise RepositoryIntegrityError(
                    f"Materialized marker escapes input directory: {path}"
                ) from error
            if (
                not path.is_file()
                or path.is_symlink()
                or _sha256_file(path) != expected_hash
            ):
                raise RepositoryIntegrityError(
                    f"Materialized marker hash mismatch: {marker}"
                )
            marker_files[str(marker)] = path
            file_hashes[str(marker)] = expected_hash
        return MaterializedDataset(
            dataset_id=snapshot.dataset_id,
            dataset_hash=snapshot.dataset_hash,
            input_dir=input_dir,
            marker_files=marker_files,
            file_hashes=file_hashes,
            manifest_path=manifest_path,
        )

    def materialize_snapshot(
        self,
        snapshot: DatasetSnapshot,
        input_dir: str | Path,
    ) -> MaterializedDataset:
        """Atomically publish analysis-local FASTA files grouped by marker."""
        selected = self.verify_snapshot(snapshot)
        plan = self._materialization_plan(snapshot, selected)
        destination = self._local_path(
            input_dir,
            field_name="analysis input directory",
        )
        if destination.exists() and destination.is_symlink():
            raise RepositoryIntegrityError(
                f"Analysis input directory is a symlink: {destination}"
            )
        if destination.is_dir():
            existing = self._materialized_from_manifest(snapshot, destination, plan=plan)
            if existing is not None:
                return existing
            if any(destination.iterdir()):
                raise RepositoryError(
                    f"Refusing to overwrite non-empty analysis inputs: {destination}"
                )
            destination.rmdir()
        elif destination.exists():
            raise RepositoryError(
                f"Analysis input path is not a directory: {destination}"
            )
        destination.parent.mkdir(parents=True, exist_ok=True)

        staging = Path(
            tempfile.mkdtemp(
                prefix=f".{destination.name}.materializing.",
                dir=destination.parent,
            )
        )
        try:
            marker_entries: dict[str, dict[str, Any]] = {}
            for marker, (content, entry) in plan.items():
                marker_path = staging / entry["path"]
                with marker_path.open("wb") as handle:
                    handle.write(content)
                    handle.flush()
                    os.fsync(handle.fileno())
                marker_entries[marker] = entry
            manifest = {
                "schema_version": 1,
                "dataset_id": snapshot.dataset_id,
                "dataset_hash": snapshot.dataset_hash,
                "analysis_id": snapshot.analysis_id,
                "project_id": snapshot.project_id,
                "repository_revision": snapshot.repository_revision,
                "marker_files": marker_entries,
            }
            write_json_atomic(
                staging / "materialization_manifest.json",
                manifest,
            )
            os.replace(staging, destination)
        except Exception:
            if staging.exists():
                shutil.rmtree(staging)
            raise

        result = self._materialized_from_manifest(snapshot, destination, plan=plan)
        if result is None:
            raise RepositoryIntegrityError(
                "Published materialization could not be verified"
            )
        return result


__all__ = [
    "MaterializedDataset",
    "RepositoryError",
    "RepositoryIntegrityError",
    "RepositoryNotInitializedError",
    "RepositorySelectionError",
    "RepositoryWriteConflictError",
    "SequenceRepository",
]

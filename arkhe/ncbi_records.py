"""NCBI nucleotide retrieval and GenBank normalization.

The network function is intentionally small and injectable.  Scientific logic
consumes :class:`NcbiRecord` values and is fully testable from saved GenBank
fixtures.
"""

from __future__ import annotations

from dataclasses import dataclass
from io import StringIO
from typing import TYPE_CHECKING, Iterable, Mapping

if TYPE_CHECKING:
    from Bio.SeqRecord import SeqRecord


class NcbiRecordError(RuntimeError):
    pass


@dataclass(frozen=True)
class NcbiFeature:
    feature_type: str
    start: int
    end: int
    strand: int | None
    coordinates: str
    gene: str
    product: str
    note: str
    sequence: str
    qualifiers: Mapping[str, tuple[str, ...]]

    @property
    def annotation_text(self) -> str:
        return " ".join(
            value for value in (self.gene, self.product, self.note) if value
        )


@dataclass(frozen=True)
class NcbiRecord:
    accession: str
    accession_version: str
    sequence_version: str
    organism: str
    taxonomy: tuple[str, ...]
    definition: str
    molecule_type: str
    sequence: str
    features: tuple[NcbiFeature, ...]
    raw_genbank: str = ""

    @property
    def record_type(self) -> str:
        lower = self.definition.lower()
        if "complete mitochondrial genome" in lower or "mitochondrion, complete genome" in lower:
            return "complete_mitochondrial_genome"
        if len(self.sequence) >= 5000 and any(
            feature.feature_type.lower() in {"cds", "rrna"} for feature in self.features
        ):
            return "annotated_long_record"
        return "gene_or_fragment"


@dataclass(frozen=True)
class FetchResult:
    records: tuple[NcbiRecord, ...]
    failures: Mapping[str, str]


def _first(qualifiers: Mapping[str, list[str]], name: str) -> str:
    values = qualifiers.get(name, [])
    return str(values[0]).strip() if values else ""


def record_from_seqrecord(record: SeqRecord, raw_genbank: str = "") -> NcbiRecord:
    annotations = record.annotations
    accessions = annotations.get("accessions") or []
    accession = str(accessions[0] if accessions else record.id.split(".", 1)[0])
    version = str(annotations.get("sequence_version") or "")
    accession_version = record.id if "." in record.id else (
        f"{accession}.{version}" if version else accession
    )
    features: list[NcbiFeature] = []
    for feature in record.features:
        qualifiers = {
            str(key): tuple(str(item) for item in value)
            for key, value in feature.qualifiers.items()
        }
        try:
            extracted = str(feature.extract(record.seq)).upper()
        except Exception:
            extracted = ""
        features.append(
            NcbiFeature(
                feature_type=str(feature.type),
                start=int(feature.location.start),
                end=int(feature.location.end),
                strand=feature.location.strand,
                coordinates=str(feature.location),
                gene=_first(feature.qualifiers, "gene"),
                product=_first(feature.qualifiers, "product"),
                note=_first(feature.qualifiers, "note"),
                sequence=extracted,
                qualifiers=qualifiers,
            )
        )
    return NcbiRecord(
        accession=accession,
        accession_version=accession_version,
        sequence_version=version,
        organism=str(annotations.get("organism") or ""),
        taxonomy=tuple(str(item) for item in annotations.get("taxonomy") or ()),
        definition=str(record.description or ""),
        molecule_type=str(annotations.get("molecule_type") or ""),
        sequence=str(record.seq).upper(),
        features=tuple(features),
        raw_genbank=raw_genbank,
    )


def parse_genbank_text(text: str) -> tuple[NcbiRecord, ...]:
    """Parse one or more GenBank records without network access."""
    try:
        from Bio import SeqIO
    except ImportError as error:
        raise NcbiRecordError(
            "Biopython is required for GenBank parsing; install requirements.txt"
        ) from error
    try:
        records = tuple(SeqIO.parse(StringIO(text), "genbank"))
    except Exception as error:
        raise NcbiRecordError(f"Could not parse GenBank text: {error}") from error
    if not records:
        raise NcbiRecordError("GenBank text did not contain any records")
    normalized: list[NcbiRecord] = []
    for record in records:
        buffer = StringIO()
        SeqIO.write(record, buffer, "genbank")
        normalized.append(record_from_seqrecord(record, buffer.getvalue()))
    return tuple(normalized)


def fetch_genbank_records(
    accessions: Iterable[str],
    *,
    email: str,
    api_key: str | None = None,
    tool: str = "ARKHE",
) -> FetchResult:
    """Fetch a small accession batch through NCBI Entrez.

    This function does not retry, install software, or modify user settings.
    Callers decide whether a failure should be retried.
    """
    requested = tuple(dict.fromkeys(str(item).strip() for item in accessions if str(item).strip()))
    if not requested:
        return FetchResult((), {})
    try:
        from Bio import Entrez
    except ImportError as error:
        raise NcbiRecordError(
            "Biopython is required for NCBI retrieval; install requirements.txt"
        ) from error
    if not email.strip() or "@" not in email:
        raise ValueError("A contact email is required for NCBI Entrez requests")
    Entrez.email = email.strip()
    Entrez.tool = tool
    if api_key:
        Entrez.api_key = api_key
    try:
        with Entrez.efetch(
            db="nuccore",
            id=",".join(requested),
            rettype="gbwithparts",
            retmode="text",
        ) as handle:
            text = handle.read()
        records = parse_genbank_text(text)
    except Exception as error:
        message = f"NCBI fetch failed: {error}"
        return FetchResult((), {accession: message for accession in requested})
    returned = {
        value
        for record in records
        for value in (record.accession, record.accession_version)
    }
    failures = {
        accession: "NCBI response did not contain this accession"
        for accession in requested
        if accession not in returned and accession.split(".", 1)[0] not in returned
    }
    return FetchResult(records, failures)

"""Annotation-aware COI/16S/18S/28S identification and feature extraction."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Literal

from .ncbi_records import NcbiFeature, NcbiRecord


GeneName = Literal["COI", "16S", "18S", "28S"]
GENE_NAMES: tuple[GeneName, ...] = ("COI", "16S", "18S", "28S")


@dataclass(frozen=True)
class GeneMatch:
    gene: GeneName
    feature: NcbiFeature
    confidence: Literal["high", "review"]
    evidence: tuple[str, ...]


def _normalized(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", text.lower()).strip()


def _context(record: NcbiRecord, feature: NcbiFeature) -> str:
    qualifiers = " ".join(
        item for values in feature.qualifiers.values() for item in values
    )
    return _normalized(
        " ".join(
            (
                feature.feature_type,
                feature.gene,
                feature.product,
                feature.note,
                qualifiers,
                record.definition,
                record.molecule_type,
            )
        )
    )


def identify_feature_gene(record: NcbiRecord, feature: NcbiFeature) -> GeneName | None:
    """Identify a target only when feature annotation and context agree."""
    text = _context(record, feature)
    feature_type = feature.feature_type.lower()
    mitochondrial = any(
        token in text
        for token in ("mitochond", "mitogenome", "rrnl", "cox1", "coi", "co1")
    )
    if feature_type in {"cds", "gene"} and (
        re.search(r"\b(?:cox\s*1|coi|co1)\b", text)
        or "cytochrome c oxidase subunit i" in text
        or "cytochrome oxidase subunit 1" in text
    ):
        return "COI"
    if feature_type in {"rrna", "gene", "misc_rna"}:
        if re.search(r"\b16s\b", text) or re.search(r"\brrnl\b", text):
            return "16S"
        if re.search(r"\b18s\b", text) or re.search(r"\bssu\b", text):
            return "18S"
        if re.search(r"\b28s\b", text) or re.search(r"\blsu\b", text):
            return "28S"
        if "large subunit ribosomal rna" in text:
            return "16S" if mitochondrial else "28S"
        if "small subunit ribosomal rna" in text and not mitochondrial:
            return "18S"
    return None


def identify_record_targets(record: NcbiRecord) -> tuple[GeneMatch, ...]:
    specific: list[GeneMatch] = []
    fallback_genes: list[GeneMatch] = []
    for feature in record.features:
        gene = identify_feature_gene(record, feature)
        if gene is None or not feature.sequence:
            continue
        evidence = tuple(
            value
            for value in (
                f"feature_type={feature.feature_type}",
                f"gene={feature.gene}" if feature.gene else "",
                f"product={feature.product}" if feature.product else "",
                f"coordinates={feature.coordinates}",
            )
            if value
        )
        match = GeneMatch(gene, feature, "high", evidence)
        if feature.feature_type.lower() == "gene":
            fallback_genes.append(match)
        else:
            specific.append(match)
    genes_with_specific_features = {match.gene for match in specific}
    return tuple(
        (*specific, *(match for match in fallback_genes if match.gene not in genes_with_specific_features))
    )


def matches_for_expected_gene(
    record: NcbiRecord,
    expected_gene: str,
) -> tuple[GeneMatch, ...]:
    matches = identify_record_targets(record)
    if expected_gene == "auto":
        return matches
    return tuple(match for match in matches if match.gene == expected_gene)

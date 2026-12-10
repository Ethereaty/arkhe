"""Shared COI translation primitives.

This module is intentionally independent from the interactive application so
marker QC and codon-aware alignment use the same genetic-code definitions.
"""

from __future__ import annotations

from typing import Mapping


SUPPORTED_GENETIC_CODES = (1, 2, 4, 5, 9, 13, 14, 21)

STANDARD_GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

GENETIC_CODE_OVERRIDES = {
    1: {},
    2: {"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"},
    4: {"TGA": "W"},
    5: {"AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"},
    9: {"AAA": "N", "AGA": "S", "AGG": "S", "TGA": "W"},
    13: {"AGA": "G", "AGG": "G", "ATA": "M", "TGA": "W"},
    14: {"AAA": "N", "AGA": "S", "AGG": "S", "TAA": "Y", "TGA": "W"},
    21: {"AAA": "N", "AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"},
}


def genetic_code_table(genetic_code: int) -> dict[str, str]:
    """Return one explicitly selected supported NCBI translation table."""
    if genetic_code not in SUPPORTED_GENETIC_CODES:
        raise ValueError(
            f"Unsupported NCBI genetic code {genetic_code}; "
            f"select one of {SUPPORTED_GENETIC_CODES}."
        )
    table = dict(STANDARD_GENETIC_CODE)
    table.update(GENETIC_CODE_OVERRIDES[genetic_code])
    return table


def translate_codon(codon: str, table: Mapping[str, str]) -> str:
    """Translate one complete codon, retaining explicit gap/ambiguity states."""
    normalized = codon.upper().replace("U", "T")
    if normalized == "---":
        return "-"
    if "-" in normalized:
        raise ValueError(f"partial-codon gap in {codon!r}")
    if any(base not in "ACGT" for base in normalized):
        return "X"
    return table[normalized]

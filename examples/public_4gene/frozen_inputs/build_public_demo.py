#!/usr/bin/env python3
"""Build the frozen public demo from exact EMBL records, with annotation QA.

Offline rebuild (only frozen public records are required):
  python3 build_public_demo.py --output /tmp/arkhe-public-rebuilt

Optional one-time assembly from separately supplied public source batches:
  python3 build_public_demo.py --accessions ../accessions.tsv \
    --cache /path/to/public-ena-cache \
    --fresh-bundle source_records/discocelis_download.embl

No sequence is selected by a best-looking tree or adjusted to force a QC pass.
CDS frame correction comes only from the INSDC codon_start annotation.
"""

import argparse
import csv
import hashlib
import io
import json
import shutil
from collections import defaultdict
from itertools import product
from pathlib import Path

import Bio
from Bio import SeqIO
from Bio.Seq import Seq


HERE = Path(__file__).resolve().parent
GENES = ("COI", "16S", "18S", "28S")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def read_blocks(path):
    """Keep each exact record block, including its original record terminator."""
    chunks = path.read_bytes().splitlines(keepends=True)
    block = []
    for line in chunks:
        block.append(line)
        if line.strip() == b"//":
            raw = b"".join(block)
            record = SeqIO.read(io.StringIO(raw.decode("utf-8")), "embl")
            yield record.id, raw
            block = []
    if b"".join(block).strip():
        raise ValueError(f"Unterminated EMBL record: {path.name}")


def dump_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def feature_for(record, gene):
    selected = []
    organelles = [value.lower() for feature in record.features if feature.type == "source" for value in feature.qualifiers.get("organelle", [])]
    for feature in record.features:
        values = " ".join(feature.qualifiers.get("gene", []) + feature.qualifiers.get("product", [])).lower()
        evidence = "explicit gene/product qualifier"
        if gene == "COI":
            matches = feature.type == "CDS" and (
                "cox1" in values or "cytochrome c oxidase subunit i" in values
                or "cytochrome c oxidase subunit 1" in values
            )
        else:
            matches = feature.type == "rRNA" and gene.lower() in values
            # These nine accession-specific aliases are explicitly declared in
            # the original demo table. Never apply this inference to new data.
            contextual_aliases = {
                "MW376585.1": ("16S", "large subunit ribosomal RNA", True),
                "MW376596.1": ("16S", "large subunit ribosomal RNA", True),
                "MW376599.1": ("16S", "large subunit ribosomal RNA", True),
                "MW376740.1": ("18S", "small subunit ribosomal RNA", False),
                "MW376751.1": ("18S", "small subunit ribosomal RNA", False),
                "MW376754.1": ("18S", "small subunit ribosomal RNA", False),
                "MW377493.1": ("28S", "large subunit ribosomal RNA", False),
                "MW377504.1": ("28S", "large subunit ribosomal RNA", False),
                "MW377507.1": ("28S", "large subunit ribosomal RNA", False),
            }
            if not matches and record.id in contextual_aliases:
                expected_gene, expected_product, mitochondrial = contextual_aliases[record.id]
                matches = (
                    feature.type == "rRNA" and gene == expected_gene
                    and values == expected_product.lower()
                    and ("mitochondrion" in organelles) == mitochondrial
                    and "Polycladida" in record.annotations.get("taxonomy", [])
                )
                evidence = "accession-specific mapping from original public demo table; verified annotated ribosomal subunit, Polycladida taxonomy and mitochondrial organelle presence/absence"
        if matches:
            selected.append((feature, evidence))
    if len(selected) != 1:
        raise ValueError(f"{record.id}: expected one annotated {gene} feature, found {len(selected)}")
    return selected[0]


def write_fasta(path, records):
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def assemble(args, output, rows):
    source_dir = output / "source_records"
    source_dir.mkdir(parents=True, exist_ok=True)
    requested = {row["accession"] for row in rows}
    found = {}
    catalog = {}
    sources = [(p, "historical_cache") for p in sorted(args.cache.glob("*.embl"))]
    sources.append((args.fresh_bundle, "live_retrieval"))
    for path, origin in sources:
        container_hash = sha256(path.read_bytes())
        for accession, raw in read_blocks(path):
            if accession not in requested:
                continue
            if accession in found and found[accession] != raw:
                raise ValueError(f"Conflicting raw records for {accession}")
            found[accession] = raw
            catalog[accession] = {
                "provider": "European Nucleotide Archive (INSDC mirror)",
                "record_url": f"https://www.ebi.ac.uk/ena/browser/view/{accession}",
                "download_url": f"https://www.ebi.ac.uk/ena/browser/api/embl/{accession}",
                "retrieval_origin": origin,
                "retrieved_on": "2026-09-05" if origin == "live_retrieval" else None,
                "historical_cache_date_label": "2026-07-28" if origin == "historical_cache" else None,
                "retrieval_note": (
                    "Retrieved directly from ENA for this demo."
                    if origin == "live_retrieval" else
                    "Reused an exact public ENA record from the 2026-07-28 audit cache; original retrieval timestamp was not recorded."
                ),
                "original_container_name": path.name,
                "original_container_sha256": container_hash,
                "source_record_file": f"source_records/{accession}.embl",
                "source_record_sha256": sha256(raw),
            }
    if requested != set(found):
        raise ValueError(f"Missing exact accession versions: {sorted(requested - set(found))}")
    for accession, raw in found.items():
        (source_dir / f"{accession}.embl").write_bytes(raw)
    dump_json(source_dir / "source_catalog.json", catalog)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accessions", type=Path, default=HERE / "accessions.tsv")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--fresh-bundle", type=Path)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(args.accessions.open(), delimiter="\t"))
    assert len(rows) == 20, "Demo is frozen to exactly 20 requested accessions."
    assert len({row["accession"] for row in rows}) == 20
    assert len({row["taxon_id"] for row in rows}) == 5
    assert {row["expected_gene"] for row in rows} == set(GENES)
    if args.accessions.resolve() != output / "accessions.tsv":
        shutil.copyfile(args.accessions, output / "accessions.tsv")
    if args.cache:
        if args.fresh_bundle is None:
            parser.error("--cache requires --fresh-bundle")
        assemble(args, output, rows)
    elif output != HERE:
        shutil.copytree(HERE / "source_records", output / "source_records", dirs_exist_ok=True)
    catalog = json.loads((output / "source_records/source_catalog.json").read_text())
    (output / "inputs").mkdir(exist_ok=True)
    (output / "raw_features").mkdir(exist_ok=True)
    by_gene = defaultdict(list)
    raw_by_gene = defaultdict(list)
    amino_acids = []
    identities = defaultdict(set)
    taxon_gene_sets = defaultdict(set)
    manifest_records = []
    for row in rows:
        accession, gene, taxon = row["accession"], row["expected_gene"], row["taxon_id"]
        source_info = catalog[accession]
        source_path = output / source_info["source_record_file"]
        raw_record = source_path.read_bytes()
        assert sha256(raw_record) == source_info["source_record_sha256"]
        record = SeqIO.read(io.StringIO(raw_record.decode("utf-8")), "embl")
        assert record.id == accession
        organism = record.annotations["organism"]
        assert organism == row["display_name"], (accession, organism, row["display_name"])
        source_features = [f for f in record.features if f.type == "source"]
        assert len(source_features) == 1
        qualifiers = source_features[0].qualifiers
        identity = tuple((key, tuple(qualifiers.get(key, []))) for key in ("isolate", "specimen_voucher"))
        assert any(values for _, values in identity), f"No specimen identity in {accession}"
        identities[taxon].add(identity)
        taxon_gene_sets[taxon].add(gene)
        feature, gene_evidence = feature_for(record, gene)
        assert len(feature.location.parts) == 1, "Compound coordinates require a reviewed policy."
        assert feature.location.strand == 1, "This frozen example expects annotated forward-strand features."
        sequence = str(feature.extract(record.seq)).upper()
        assert set(sequence) <= set("ACGTRYSWKMBDHVN"), f"Invalid IUPAC nucleotide in {accession}"
        ambiguous_bases = {base: sequence.count(base) for base in sorted(set(sequence) - set("ACGT"))}
        raw_by_gene[gene].append((taxon, sequence))
        left_trim, right_trim = 0, 0
        coding = None
        if gene == "COI":
            genetic_code = int(feature.qualifiers["transl_table"][0])
            codon_start = int(feature.qualifiers["codon_start"][0])
            assert genetic_code == 9 and codon_start in (1, 2, 3)
            left_trim = codon_start - 1
            after_left = sequence[left_trim:]
            right_trim = len(after_left) % 3
            analysis_sequence = after_left[:-right_trim] if right_trim else after_left
            translation = str(Seq(analysis_sequence).translate(table=genetic_code))
            annotated_translation = "".join(feature.qualifiers["translation"][0].split())
            full_translation_match = translation == annotated_translation
            partial_aa = None
            if not full_translation_match:
                # INSDC may annotate one amino acid from an unambiguous partial
                # terminal codon (e.g. GG -> Gly under table 9). Do not pad DNA.
                assert right_trim and annotated_translation[:-1] == translation, f"Translation disagreement for {accession}"
                partial_bases = after_left[-right_trim:]
                possibilities = {
                    str(Seq(partial_bases + "".join(suffix)).translate(table=genetic_code))
                    for suffix in product("ACGT", repeat=3-right_trim)
                }
                assert possibilities == {annotated_translation[-1]}, f"Ambiguous partial codon translation for {accession}"
                partial_aa = annotated_translation[-1]
            assert "*" not in translation and "X" not in translation
            amino_acids.append((taxon, translation))
            coding = {
                "annotation_codon_start": codon_start,
                "annotation_translation_table": genetic_code,
                "analysis_reading_frame": 1,
                "analysis_genetic_code": genetic_code,
                "left_partial_codon_bases_removed": left_trim,
                "right_partial_codon_bases_removed": right_trim,
                "translated_amino_acids": len(translation),
                "internal_stop_count": translation.count("*"),
                "annotation_translation_exact_match": full_translation_match,
                "complete_codon_translation_matches_annotation_prefix": True,
                "annotation_terminal_partial_codon_amino_acid_omitted": partial_aa,
                "translation_sha256": sha256(translation.encode()),
            }
        else:
            analysis_sequence = sequence
        by_gene[gene].append((taxon, analysis_sequence))
        manifest_records.append({
            **row, **source_info,
            "record_organism": organism,
            "gene_assignment_evidence": gene_evidence,
            "record_taxonomy": record.annotations.get("taxonomy", []),
            "record_references": [{"title": ref.title, "authors": ref.authors, "journal": ref.journal, "pubmed_id": ref.pubmed_id, "doi": getattr(ref, "doi", "")} for ref in record.annotations.get("references", [])],
            "source_qualifiers": qualifiers,
            "record_sequence_length": len(record),
            "record_sequence_sha256": sha256(str(record.seq).upper().encode()),
            "annotated_feature_type": feature.type,
            "annotated_feature_location": str(feature.location),
            "annotated_feature_qualifiers": feature.qualifiers,
            "feature_start_1based_inclusive": int(feature.location.start) + 1,
            "feature_end_1based_inclusive": int(feature.location.end),
            "feature_strand": feature.location.strand,
            "raw_feature_length": len(sequence),
            "ambiguous_base_counts_retained": ambiguous_bases,
            "raw_feature_sequence_sha256": sha256(sequence.encode()),
            "analysis_start_1based_inclusive": int(feature.location.start) + 1 + left_trim,
            "analysis_end_1based_inclusive": int(feature.location.end) - right_trim,
            "analysis_sequence_length": len(analysis_sequence),
            "analysis_sequence_sha256": sha256(analysis_sequence.encode()),
            "coding_validation": coding,
        })
    for taxon, values in identities.items():
        assert len(values) == 1, f"Cross-gene specimen mismatch for {taxon}: {values}"
        assert taxon_gene_sets[taxon] == set(GENES)
    for gene in GENES:
        assert len(by_gene[gene]) == 5
        write_fasta(output / "inputs" / f"{gene}.fasta", by_gene[gene])
        write_fasta(output / "raw_features" / f"{gene}.fasta", raw_by_gene[gene])
    write_fasta(output / "raw_features" / "COI.translation.fasta", amino_acids)
    files = [output / "accessions.tsv"] + sorted((output / "inputs").glob("*.fasta")) + sorted((output / "raw_features").glob("*.fasta"))
    manifest = {
        "schema_version": 1,
        "dataset_id": "arkhe_public_4gene_5taxa_frozen_20260905",
        "purpose": "Public-only technical integration validation, not a species delimitation study or a publication-grade phylogeny.",
        "taxonomic_conclusion": False,
        "public_accession_only": True,
        "specimen_mapping": "Every taxon's four accessions have an identical annotated specimen_voucher or isolate. No cross-specimen stitching or taxonomy updates were performed.",
        "outgroup_taxon_id": "Cestoplana_rubrocincta",
        "taxon_count": 5,
        "record_count": 20,
        "gene_counts": {gene: len(by_gene[gene]) for gene in GENES},
        "input_policy": "Extract annotated CDS/rRNA feature. For COI only, honor codon_start and remove incomplete terminal codon bases; require exact match of complete-codon translation to the annotated amino-acid prefix under table 9. An additional annotated terminal amino acid is allowed only if every completion of the original partial codon implies it. Retain complete original features and IUPAC ambiguity characters separately. No common-length clipping, padding, or internal edits.",
        "software": {"biopython": Bio.__version__, "builder_sha256": sha256(Path(__file__).read_bytes())},
        "files": {str(path.relative_to(output)): sha256(path.read_bytes()) for path in files},
        "records": manifest_records,
    }
    dump_json(output / "manifest.json", manifest)
    with (output / "record_qc.tsv").open("w") as handle:
        fields = ["accession", "taxon_id", "expected_gene", "record_organism", "raw_feature_length", "analysis_sequence_length", "analysis_start_1based_inclusive", "analysis_end_1based_inclusive"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(manifest_records)
    checksums = []
    for path in sorted(output.rglob("*")):
        if path.is_file() and path.name != "SHA256SUMS" and "__pycache__" not in path.parts:
            checksums.append(f"{sha256(path.read_bytes())}  {path.relative_to(output)}\n")
    (output / "SHA256SUMS").write_text("".join(checksums))
    print(json.dumps({"output": str(output), "taxa": 5, "records": 20, "gene_counts": manifest["gene_counts"], "COI_complete_codon_translation_matches": len(amino_acids), "COI_full_annotation_translation_matches": sum(bool(item["coding_validation"] and item["coding_validation"]["annotation_translation_exact_match"]) for item in manifest_records), "cross_gene_specimen_identity_matches": len(identities)}, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Generate immutable golden outputs from the pre-audit TreeWeaver backup."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
BASELINE_SCRIPT = REPO_ROOT / "backups" / "pre-audit" / "TreeWeaver.py"
INPUT_DIR = REPO_ROOT / "tests" / "fixtures" / "inputs"
REFERENCE_DIR = REPO_ROOT / "tests" / "fixtures" / "reference"
DEFAULT_OUTPUT = REPO_ROOT / "tests" / "fixtures" / "golden" / "pre_audit"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_pre_audit_module():
    spec = importlib.util.spec_from_file_location("arkhe_pre_audit_baseline", BASELINE_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load pre-audit script: {BASELINE_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def write_cleaned_inputs(treeweaver, output_root: Path) -> dict[str, Path]:
    cleaned_dir = output_root / "01_cleaned"
    cleaned_dir.mkdir(parents=True)
    specs = [
        ("18S", "18S_raw.fasta", "rDNA"),
        ("28S", "28S_raw.fasta", "rDNA"),
        ("COI", "COI_codon_aligned.fasta", "protein-coding"),
    ]
    cleaned_paths: dict[str, Path] = {}
    header_rows = []
    qc_rows = []
    for gene_name, filename, marker_type in specs:
        input_path = INPUT_DIR / filename
        output_path = cleaned_dir / f"{gene_name}_clean.fasta"
        records = treeweaver.parse_fasta(input_path)
        clean_headers = treeweaver.clean_headers_with_suffixes(record.header for record in records)
        treeweaver.write_fasta(records, clean_headers, output_path)
        cleaned_paths[gene_name] = output_path
        gene_input = treeweaver.GeneInput(gene_name, input_path, marker_type, "raw")
        qc_rows.extend(treeweaver.make_qc_rows(gene_input, records, clean_headers))
        header_rows.extend(
            {
                "gene": gene_name,
                "old_header": record.header,
                "clean_header": clean_header,
            }
            for record, clean_header in zip(records, clean_headers)
        )

    treeweaver.write_tsv(
        cleaned_dir / "header_cleaning_map.tsv",
        header_rows,
        ["gene", "old_header", "clean_header"],
    )
    treeweaver.write_tsv(
        cleaned_dir / "fasta_qc_report.tsv",
        qc_rows,
        [
            "gene",
            "marker_type",
            "file_status",
            "input_path",
            "sequence_count",
            "all_lengths",
            "file_equal_length",
            "file_has_gap",
            "old_header",
            "clean_header",
            "sequence_length",
            "record_has_gap",
            "duplicate_header",
            "empty_header",
            "header_has_space",
            "header_has_non_ascii",
            "header_has_dangerous_char",
            "sequence_has_illegal_char",
            "illegal_sequence_chars",
        ],
    )
    return cleaned_paths


def write_current_codon_outputs(treeweaver, coi_path: Path, output_root: Path) -> None:
    codon_dir = output_root / "05_codon_processing"
    codon_dir.mkdir(parents=True)
    records = treeweaver.parse_fasta(coi_path)
    headers = [record.header for record in records]
    treeweaver.write_fasta(records, headers, codon_dir / "COI123_current.fasta")
    coi12_records = treeweaver.make_coi12_records(records)
    treeweaver.write_fasta(coi12_records, headers, codon_dir / "COI12_current.fasta")
    coi3_records = [
        treeweaver.FastaRecord(record.header, record.sequence[2::3])
        for record in records
    ]
    treeweaver.write_fasta(coi3_records, headers, codon_dir / "COI3_reference_only.fasta")


def write_mrbayes_outputs(treeweaver, concat_outputs: dict[str, Path], output_root: Path) -> None:
    partition_models = (
        "nst=2 rates=gamma",
        "nst=6 rates=invgamma",
        "nst=1 rates=equal",
    )
    for directory_name, outgroups in [
        ("08_mrbayes_no_outgroup", []),
        ("08_mrbayes_with_outgroup", ["Outgroup_taxon"]),
    ]:
        settings = treeweaver.MrBayesSettings(
            outgroups=outgroups,
            ngen=10000,
            samplefreq=100,
            nchains=4,
            nruns=2,
            burnin=25,
            burnin_mode="fixture",
            log_filename="BI_log.txt",
            partition_models=partition_models,
        )
        treeweaver.generate_mrbayes_nexus_files(
            settings,
            input_matrix=concat_outputs["fasta"],
            partition_file=concat_outputs["partitions_txt"],
            info_file=concat_outputs["info"],
            output_dir=output_root / directory_name,
        )


def write_tree_outputs(treeweaver, output_root: Path) -> None:
    mismatch_dir = output_root / "09_final_tree_mismatched_taxa"
    treeweaver.merge_ml_bi_support_files(
        INPUT_DIR / "ml_mismatched.treefile",
        INPUT_DIR / "bi_mismatched.con.tre",
        mismatch_dir,
    )
    reroot_dir = output_root / "09_final_tree_reroot"
    reroot_dir.mkdir(parents=True)
    tree = treeweaver.parse_tree_file(INPUT_DIR / "reroot_input.treefile")
    rooted = treeweaver.root_tree_at_outgroup(tree, "Outgroup_taxon")
    treeweaver.write_text(reroot_dir / "rerooted_current.treefile", treeweaver.tree_to_newick(rooted))


def normalize_text_outputs(output_root: Path) -> None:
    output_text = str(output_root.resolve())
    repository_text = str(REPO_ROOT.resolve())
    for path in sorted(output_root.rglob("*")):
        if not path.is_file():
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        normalized = text.replace(output_text, "<FIXTURE_ROOT>")
        normalized = normalized.replace(repository_text, "<REPO_ROOT>")
        with path.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(normalized)


def write_manifest(output_root: Path) -> None:
    manifest_path = output_root / "fixture_manifest.json"
    input_hashes = {
        path.relative_to(REPO_ROOT).as_posix(): sha256(path)
        for directory in (INPUT_DIR, REFERENCE_DIR)
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }
    output_hashes = {
        path.relative_to(output_root).as_posix(): sha256(path)
        for path in sorted(output_root.rglob("*"))
        if path.is_file() and path != manifest_path
    }
    manifest = {
        "fixture_version": "pre-audit",
        "baseline_treeweaver_sha256": sha256(BASELINE_SCRIPT),
        "inputs": input_hashes,
        "outputs": output_hashes,
    }
    with manifest_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")


def generate(output_root: Path) -> None:
    output_root = output_root.resolve()
    if output_root.exists():
        raise FileExistsError(
            f"Refusing to overwrite golden fixture directory: {output_root}"
        )
    output_root.mkdir(parents=True)
    treeweaver = load_pre_audit_module()
    cleaned = write_cleaned_inputs(treeweaver, output_root)
    write_current_codon_outputs(treeweaver, cleaned["COI"], output_root)
    gene_inputs = [
        treeweaver.GeneFastaInput(gene_name, cleaned[gene_name])
        for gene_name in ("18S", "28S", "COI")
    ]
    concat_outputs = treeweaver.concatenate_gene_matrices_to_files(
        gene_inputs,
        "strict",
        output_root / "06_concat",
    )
    write_mrbayes_outputs(treeweaver, concat_outputs, output_root)
    write_tree_outputs(treeweaver, output_root)
    normalize_text_outputs(output_root)
    write_manifest(output_root)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    generate(args.output)
    print(f"Generated pre-audit fixtures: {args.output.resolve()}")


if __name__ == "__main__":
    main()

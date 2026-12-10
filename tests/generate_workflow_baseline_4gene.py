#!/usr/bin/env python3
"""Generate immutable four-gene golden outputs from the current public API."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import shlex
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"
FIXTURE_ROOT = REPO_ROOT / "tests" / "fixtures" / "workflow_baseline_4gene"
INPUT_DIR = FIXTURE_ROOT / "inputs"
DEFAULT_OUTPUT = FIXTURE_ROOT / "golden"
GENE_ORDER = ("COI", "16S", "18S", "28S")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_treeweaver():
    spec = importlib.util.spec_from_file_location("arkhe_workflow_baseline", ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load TreeWeaver: {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def normalize_text_outputs(output_root: Path) -> None:
    replacements = {
        str(output_root.resolve()): "<FIXTURE_ROOT>",
        str(REPO_ROOT.resolve()): "<REPO_ROOT>",
    }
    for path in sorted(output_root.rglob("*")):
        if not path.is_file():
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        for source, replacement in replacements.items():
            text = text.replace(source, replacement)
        with path.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)


def write_manifest(output_root: Path) -> None:
    manifest_path = output_root / "fixture_manifest.json"
    manifest = {
        "fixture_version": 1,
        "purpose": "pre-workflow-ux-refactor four-gene baseline",
        "baseline_commit": "4721fdf234c398556156107e26fc83b8f2cdfcc2",
        "inputs": {
            path.relative_to(FIXTURE_ROOT).as_posix(): sha256(path)
            for path in sorted(INPUT_DIR.rglob("*"))
            if path.is_file()
        },
        "outputs": {
            path.relative_to(output_root).as_posix(): sha256(path)
            for path in sorted(output_root.rglob("*"))
            if path.is_file() and path != manifest_path
        },
    }
    with manifest_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")


def generate(output_root: Path) -> None:
    output_root = output_root.resolve()
    if output_root.exists():
        raise FileExistsError(f"Refusing to overwrite golden fixture directory: {output_root}")
    output_root.mkdir(parents=True)
    treeweaver = load_treeweaver()

    gene_inputs = [
        treeweaver.GeneFastaInput(gene_name, INPUT_DIR / f"{gene_name}.fasta")
        for gene_name in GENE_ORDER
    ]
    overlap_dir = output_root / "taxon_overlap"
    treeweaver.write_taxon_overlap_outputs(
        gene_inputs,
        overlap_dir / "taxon_overlap.tsv",
        overlap_dir / "taxon_overlap_summary.txt",
    )
    concat_outputs = treeweaver.concatenate_gene_matrices_to_files(
        gene_inputs,
        "allow-missing",
        output_root / "06_concat",
    )

    mrbayes_settings = treeweaver.AnalysisConfig(
        outgroup=("Outgroup_taxon",),
        partition_models=(
            "nst=6 rates=invgamma",
            "nst=6 rates=gamma",
            "nst=2 rates=gamma",
            "nst=6 rates=invgamma",
        ),
        ngen=10000,
        samplefreq=100,
        nchains=4,
        nruns=2,
        burnin=25,
        burnin_mode="fixture",
        log_filename="BI_log.txt",
    )
    treeweaver.generate_mrbayes_nexus_files(
        mrbayes_settings,
        input_matrix=concat_outputs["fasta"],
        partition_file=concat_outputs["partitions_txt"],
        info_file=concat_outputs["info"],
        output_dir=output_root / "08_mrbayes",
    )

    iqtree_settings = treeweaver.IqtreeRunSettings(
        executable="iqtree2",
        alignment_path=concat_outputs["fasta"],
        sequence_type="DNA",
        partition_path=concat_outputs["partitions_txt"],
        model_args=["-m", "MFP+MERGE"],
        bootstrap_args=["-B", "1000"],
        prefix="ML_multigene",
        threads="2",
        redo=False,
        preset_name="formal-common-baseline",
        model_description="-m MFP+MERGE",
        bootstrap_type="ultrafast bootstrap (-B)",
        bootstrap_count="1000",
        use_bnni=True,
        extra_args=[],
    )
    command = treeweaver.build_iqtree_command(iqtree_settings)
    command_dir = output_root / "07_iqtree"
    command_dir.mkdir()
    normalized_command = [
        token.replace(str(output_root), "<FIXTURE_ROOT>").replace(
            str(REPO_ROOT.resolve()), "<REPO_ROOT>"
        )
        for token in command
    ]
    treeweaver.write_text(
        command_dir / "iqtree_command.txt",
        shlex.join(normalized_command) + "\n",
    )

    normalize_text_outputs(output_root)
    write_manifest(output_root)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    generate(args.output)
    print(f"Generated four-gene workflow baseline: {args.output.resolve()}")


if __name__ == "__main__":
    main()

"""Replay public annotated animal COI records with the real Arkhe analysis CLI."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from Bio import Phylo, SeqIO
from Bio.Seq import Seq

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from arkhe.accession_input import (AccessionRequest, AccessionStatus, assess_accessions,
                                   confirm_accession_candidates, write_accession_audit)
from arkhe.ncbi_records import record_from_seqrecord
from arkhe.project import ProjectGeneConfig, ProjectStore


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load(group):
    with (BASE / "examples_manifest.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    hits = []
    for row in rows:
        if group != "mixed" and row["example"] != group:
            continue
        acc = row["accession"]
        path = BASE / row["example"] / (acc + ".embl")
        check(hashlib.sha256(path.read_bytes()).hexdigest() == row["record_sha256"], acc)
        record = SeqIO.read(path, "embl")
        check(record.id == acc and row["example"].capitalize() in record.annotations["taxonomy"], acc)
        request = AccessionRequest(acc, "COI", "ingroup", row["taxon_id"])
        hit, = assess_accessions([request], [record_from_seqrecord(record)])
        check(hit.status == AccessionStatus.CONFIRMED and hit.transl_tables == (row["transl_table"],)
              and hit.codon_start == 1 and hit.feature_coordinates == row["coordinates"]
              and hashlib.sha256(hit.sequence.encode()).hexdigest() == row["cds_sha256"], acc)
        feature, = [f for f in record.features if f.type == "CDS" and str(f.location) == hit.feature_coordinates]
        protein = str(Seq(hit.sequence).translate(table=int(row["transl_table"]))).removesuffix("*")
        check("*" not in protein and protein == feature.qualifiers["translation"][0], acc)
        hits.append(hit)
        print(acc, hit.status.value, len(hit.sequence), hit.transl_tables, "translation verified")
    return hits


def read(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=["arthropoda", "vertebrata", "mixed"])
    parser.add_argument("output", type=Path, help="New directory outside the checkout")
    args = parser.parse_args()
    dest = args.output.resolve()
    check(not dest.is_relative_to(BASE.parent), "Use a directory outside the source tree")
    dest.mkdir(parents=True, exist_ok=False)
    os.environ.update(ARKHE_CONFIG_HOME=str(dest), ARKHE_LANGUAGE="en", PYTHONPATH=str(BASE.parent),
                      ARKHE_TOOL_HOME=str(dest / "tools"), TMPDIR=str(dest))
    tools = dict(mafft=shutil.which("mafft"), clipkit=shutil.which("clipkit"),
                 iqtree=shutil.which("iqtree3") or shutil.which("iqtree2") or shutil.which("iqtree"))
    check(all(tools.values()), "Need MAFFT, ClipKIT and IQ-TREE")
    (dest / "config.json").write_text(json.dumps(dict(schema_version=1, tools=tools,
        mafft_command=tools["mafft"], trim_command=tools["clipkit"], iqtree_command=tools["iqtree"])))
    params = dest / "parameters.json"
    params.write_text(json.dumps({"iqtree": {"model": "GTR+G", "ufboot": 1000}, "random_seed": 24680}))
    hits = load(args.group)
    project = dest / "project"
    store = ProjectStore(project)
    store.create(args.group, genes=(ProjectGeneConfig("COI", "input/raw/COI.fasta", "protein-coding"),))
    write_accession_audit(project, "\n".join(h.accession_version for h in hits), hits)
    confirm_accession_candidates(store, hits, [h.extraction_id for h in hits])
    # Explicit demonstration roles for metadata and rooting checks only.
    roles = {"arthropoda": ("Drosophila_melanogaster", "Drosophila_borborema"),
             "vertebrata": ("Pan_troglodytes", "Pongo_pygmaeus")}
    if args.group in roles:
        focal, outgroup = roles[args.group]
        store.update(focal_taxa=(focal,), biological_outgroups=(outgroup,), rooting_reference=outgroup)
    run = project / "runs" / "animals"

    def cli(action, *options):
        cmd = [sys.executable, "-m", "arkhe", "--lang", "en", "analysis", action, *options,
               "--project-root", str(project)]
        result = subprocess.run(cmd, cwd=dest, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, timeout=900)
        (dest / (action + ".log")).write_text(json.dumps(cmd) + "\n" + result.stdout)
        print(action, result.returncode, result.stdout[-500:])
        return result

    created = cli("new", "--type", "multilocus", "--goal", "maximum_likelihood",
                  "--bootstrap-repository", "--analysis-id", run.name,
                  "--parameters", str(params), "--resource-preset", "CUSTOM_1")
    if args.group == "mixed":
        check(created.returncode != 0 and not run.exists() and all(
            repr(h.accession_version) + ": " + repr(list(h.transl_tables)) in created.stdout
            for h in hits), "Mixed table guard did not list every record and stop")
        print("PASS mixed annotations blocked")
        return
    created.check_returncode()
    code = {"arthropoda": 5, "vertebrata": 2}[args.group]
    settings = read(run / "workflow.resolved.json")["resolved_parameters"]["coi"]
    check(settings["genetic_code"] == code and settings["policy"] == "GenBank transl_table"
          and "internal_stop_warning" not in settings, settings)
    cli("resume", run.name, "--non-interactive").check_returncode()
    state = read(run / "workflow_execution_status.json")
    qc = read(run / "marker_qc/COI/marker_qc.json")
    validation = read(run / "02_mafft/COI_codon_validation.json")
    check(qc["policy"]["genetic_code"] == code and qc["counts"]["pass"] == len(hits), qc)
    check(validation["passed"] and validation["genetic_code"] == code
          and not validation["internal_stop_codons"], validation)
    check("Recommended as formal result: no" in (run / "reports/warnings_summary.md").read_text(),
          "Unexpected publication recommendation")
    check("Metadata audit: PASS" in (dest / "resume.log").read_text(), "Metadata audit failed")
    expected = {h.request.taxon_id: h.sequence for h in hits}

    def fasta(name):
        data = SeqIO.to_dict(SeqIO.parse(run / name, "fasta"))
        check(set(data) == set(expected), name)
        return {k: str(r.seq).upper() for k, r in data.items()}

    check(fasta("inputs/COI.fasta") == expected, "Changed input")
    aligned = fasta("02_mafft/COI_codon_aligned.fasta")
    protein = fasta("02_mafft/COI_protein_alignment.fasta")
    trimmed = fasta("03_clipkit/COI_trimmed.fasta")
    check(trimmed == fasta("06_concat/combined_multigene.fasta"), "Matrix differs")
    columns = (run / "03_clipkit/COI_trimmed.fasta.log").read_text().splitlines()
    actions = [line.split()[1] for line in columns]
    check(len(actions) == validation["alignment_length"] and len(actions) % 3 == 0
          and all(int(row.split()[0]) == i for i, row in enumerate(columns, 1))
          and set(actions) <= {"keep", "trim"}
          and all(len(set(actions[i:i+3])) == 1 for i in range(0, len(actions), 3)),
          "Invalid codon trimming log")
    for name, seq in aligned.items():
        raw = expected[name]
        coding = raw[:-3] if Seq(raw).translate(table=code).endswith("*") else raw
        check(len(seq) == len(actions) and seq.replace("-", "") == coding
              and str(Seq(seq).translate(table=code, gap="-")) == protein[name]
              and "*" not in protein[name], name)
        check("".join(b for b, a in zip(seq, actions) if a == "keep") == trimmed[name], name)
    tree, = (run / "07_iqtree").glob("*.treefile")
    leaves = [t.name for t in Phylo.read(tree, "newick").get_terminals()]
    check(sorted(leaves) == sorted(expected), leaves)
    log = tree.with_suffix(".log").read_text().splitlines()
    command, = [line for line in log if line.startswith("Command:")]
    check(all(x in command for x in ("-m GTR+G ", "-B 1000 ", "-T 1 ", "--seed 24680 ")), command)
    summary = dict(state=state["overall_state"], settings=settings, qc=qc["counts"],
                   source_frames=validation["source_frame_checks"], aligned_nt=len(actions),
                   retained_nt=actions.count("keep"), tree_taxa=leaves, command=command,
                   warnings=[line for line in log if "WARNING:" in line],
                   likelihood=next(line for line in tree.with_suffix(".iqtree").read_text().splitlines()
                                   if "Log-likelihood of the tree:" in line))
    (dest / "checks.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("PASS", args.group, settings, len(actions), actions.count("keep"), summary["likelihood"])


if __name__ == "__main__":
    main()

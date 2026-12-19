# Public mitochondrial COI example (vertebrata)

From the checkout root with Biopython, MAFFT, ClipKIT and IQ-TREE on PATH,
choose a fresh output path outside the repository.

```sh
python3 examples/validate_animals.py vertebrata ../check-vertebrata
```

The [manifest](../examples_manifest.tsv) lists the European Nucleotide Archive
records, accession versions, retrieval date, feature coordinates and SHA-256
digests. The distributed records omit submitter contact details from the
submission reference (RL lines). Sequence data, features and authors are
unchanged. `source_record_sha256` covers the original download and
`record_sha256` covers the distributed file. The runner checks every annotated
translation, imports the COI coding features, and creates a single-marker
maximum-likelihood analysis through the multilocus workflow without specifying
a genetic code. It checks the frozen table, protein alignment, back-translation,
ClipKIT column decisions, matrix, IQ-TREE settings and tree leaves.
See checks.json, new.log and resume.log in the output directory.
Run `python3 examples/validate_animals.py mixed ../check-mixed` to verify that
inconsistent annotations stop automatic analysis creation.

Drosophila melanogaster and Pan troglodytes serve as focal taxa in their
respective examples. Drosophila borborema and Pongo pygmaeus are demonstration
rooting references only. These small datasets exercise the software. Neither
the rooting choices nor the single-marker topologies are biological conclusions.
Review IQ-TREE logs for numerical warnings, especially in the vertebrate example.

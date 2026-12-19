# Public-data reproducibility case: five taxa, four markers

**Historical reference for 0.7.0.** The original run used the development build
identified in [verification.json](../examples/public_4gene/reference_outputs/verification.json).
ARKHE completed the same public multilocus analysis in
two independently created projects with identical materialized FASTA files,
concatenated matrices, partition files and ML tree files. Within each project,
direct IQ-TREE execution reproduced the workflow tree and likelihood exactly.
Rerooting preserved the support of each nontrivial taxon split.

This is a local technical validation, not a new biological result or a claim of
general phylogenetic accuracy. Both runs retained `COMPLETED_WITH_WARNINGS`:
the data warnings were not hidden to obtain a green status.

## Input and methods

The frozen [public input package](../examples/public_4gene/frozen_inputs/DATA_PROVENANCE.md)
contains 20 exact INSDC accession versions from five polyclad taxa, with COI,
16S, 18S and 28S represented for every taxon. Voucher/isolate annotations agree
across the four markers assigned to each taxon. No unpublished sequence was
used. COI extraction respects annotated translation table 9 and codon_start;
only incomplete terminal codons are omitted, with raw records retained.

The validation used Python 3.9.6, Biopython 1.85, MAFFT 7.526, ClipKIT 2.7.0
and IQ-TREE 3.1.2 on macOS ARM64. COI underwent protein alignment and codon
back-translation; rDNA used nucleotide alignment. ClipKIT used `kpic-gappy`,
with `--codon` for COI. The ML call used partitioned DNA, GTR+G, 1,000 ultrafast
bootstrap replicates, one thread and seed 24680. MrBayes was not run.

`Cestoplana_rubrocincta` was selected as the outgroup before freezing the
analysis. `Amemiyaia_pacifica` was the demonstration focal taxon; this role
does not imply a new-species hypothesis.

## Observed results

| Check | Observed result |
|---|---|
| Sequence retention | 20 included, 0 excluded; 5 records per marker |
| Final matrix | 5 taxa x 3,516 columns |
| Partition lengths | 16S: 319; 18S: 1,705; 28S: 1,075; COI: 417 |
| Matrix cells | 14,024 A/C/G/T; 3,556 gaps out of 17,580 cells (20.23%) |
| Current primary artifacts | 22/22 passed hash and lineage checks in each run |
| Fresh-project comparison | 16/16 checks passed; four input, matrix, partition and tree hashes matched |
| Direct IQ-TREE comparison | Identical taxa, topology and tree bytes; log likelihood -6161.3496 in both calls |
| Rerooting | Same splits and supports: 76 to 76 and 54 to 54; no added root/singleton support |

The absence of missing *markers* is not the absence of missing *sites*.
The 18S records for Amemiyaia and Discocelis are longer than the dataset
median, and two original 28S records contain one ambiguity symbol each.
These four QC warnings remain in the reports. No sequence was deleted;
alignment-column trimming is a separate, recorded operation.

The unchanged [reference matrix, partition and trees](../examples/public_4gene/reference_outputs/verification.json)
are supplied with checksums. The matrix SHA-256 is
`971a132462be1fefbd238fb3be889944e54d31aa3b6fb3984ddc0fe1b8717a98`;
the unrooted ML tree SHA-256 is
`11e17a4a791a394d85912c1f6157b59e82a48623c188629b4024fca4024021c3`.

## What the verification uncovered

The exercise found failures that ordinary successful-exit checks missed:
custom parameters could be replaced by TEST settings; changed QC intermediates
could be consumed after interruption; warning-state outputs could be marked
stale; rerooting could transfer support to another split; and project-specific
record IDs could change row order across fresh projects. Each was addressed
with a specific contract and regression test. New multilocus snapshots now
record stable header ordering, while old snapshots retain their original order.

The final regression suite ran 535 tests: 534 passed and one host-specific
historical-directory test was skipped in the isolated checkout. Its underlying
six historical manifests, covering 14,517 regular scientific/development files,
were separately checked read-only and matched their original oracles; Finder
`.DS_Store` metadata was excluded. The public package also passed a relocated,
network-disabled rebuild of 12 derived files. A local wheel was installed and
its four-marker CLI exercised in an isolated virtual environment, without
changing the developer's global installation.

## Limits and use in an application

The support values 76 and 54 do not justify a strong evolutionary or species
claim. Five taxa, partial loci, alignment gaps and one chosen model are not a
sampling or model-adequacy study. Same-machine automated checks do not replace
an external user's clean-machine reproduction. Optional delimitation modules,
Bayesian convergence and broader platform validation are outside this case.

For a research application, the defensible contribution is the inspectable
chain from source records to frozen decisions, real execution, checks and
limitations. The case demonstrates how the developer identified and tested
research-workflow failure modes; it does not establish algorithmic novelty or
replace the biological research project.

Run instructions are in the [public example](../examples/public_4gene/README.md).
Retain a new run's warnings and its complete logs when reproducing it.

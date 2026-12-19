# Validation scope: 0.7.0

ARKHE is a research workflow and provenance layer, not a new alignment,
phylogenetic-inference, or species-delimitation algorithm. MAFFT, ClipKIT,
IQ-TREE and MrBayes remain the scientific engines and must be credited.

The 0.7.0 examples exercise automatic mitochondrial code selection in
[fruit flies](../examples/arthropoda/README.md) (table 5) and
[primates](../examples/vertebrata/README.md) (table 2). Both use COI alone.
The primate run produced model-boundary warnings in IQ-TREE.
The [four-gene case study](public_case_study.md) and its frozen reference
outputs document the original development build.

## What the integrity fixes enforce

- Numeric marker names such as 16S, 18S and 28S are accepted by the native CLI;
  unsafe path-like identifiers and duplicate aliases are rejected.
- Selected custom multilocus settings reach the resolved workflow rather than
  being silently replaced by a TEST preset. Invalid and conflicting choices
  fail before new project creation.
- Native schema-2 workflow source, parameters, graph and dataset identity are
  checked against the frozen run configuration before execution. The API
  validates in-memory workflow objects too.
- Existing materializations must match the exact frozen marker and sequence
  sets, header mappings and reconstructed FASTA bytes, not merely their own
  editable manifest.
- Interrupted runs recheck completed prerequisites. Changed registered QC
  output is rebuilt from the frozen input with explicit retry; it is not used
  as a new scientific input under the old identity.
- The COI alignment consumer checks its registered source before and after
  running the external tool. Native provenance is not replaced by legacy
  filename-based guesses.
- Rerooting preserves branch supports by unrooted taxon split, rather than
  leaving a label on a node object whose edge has changed. Conflicting labels
  are refused. Taxon sets, topology and pairwise tree distances are checked.
- Newly created multilocus snapshots record `header_then_sequence_id` row
  ordering. Stable taxon headers, rather than project-specific record IDs,
  determine their FASTA row order. Historical snapshots without this policy
  retain their original sequence-ID order and are not rewritten.

Hashes detect accidental drift and inconsistent edits. They are not digital
signatures or protection against a person able to coherently rewrite the
entire project and all of its integrity records. Pre-fix schema-2 runs retain
their original documents and presets; they are checked against their existing
copies without being replanned by new code. Their historical graph does not
gain a retroactive independent cryptographic seal.

## Evidence levels

| Evidence | What it can establish | What it cannot establish |
|---|---|---|
| Unit and fake-tool regressions | Parameter contracts, failures, recovery and provenance behavior | Correct operation of every real provider |
| Frozen public sequence package | Exact accessions, specimen mapping and reproducible extraction | Re-examination of the voucher specimens |
| A real five-taxon, four-gene demonstration | Execution of the specified local tool versions on one dataset | Broad accuracy, speed superiority or biological novelty |
| Direct IQ-TREE comparison using identical inputs/settings | Agreement between a wrapper call and a direct call | Independent validation of IQ-TREE's scientific model |

A successful exit, a completed DAG or 1,000 bootstrap replicates alone does not
make a phylogeny publication-ready. Biological sampling, alignment review,
model adequacy, missing data and sensitivity remain researcher decisions.
Longer MrBayes runs still require convergence diagnostics; no fixed generation
count guarantees convergence.

## Known limitations and deferred work

- ASAP, COI-tree retry handling and bPTP adapters still need isolated attempt
  directories and real-provider acceptance tests. In particular, legacy output
  directories can contain stale provider files and an empty successful exit
  is not sufficient evidence of a valid partition. Do not use these optional
  adapters for application-facing claims of validated species delimitation.
- Relaxing Marker QC frame uniqueness is not yet a supported end-to-end COI
  alignment contract. Keep the strict default; ambiguous coding frames must
  be resolved from biological/annotation evidence before alignment.
- Repository writes should be serialized. Concurrent read-check-write
  operations still need a dedicated lock/transaction design.
- The large legacy application module is a maintainability burden. Extract
  boundaries only with regression coverage; a GUI or broad rewrite is not a
  prerequisite for a credible narrow research-software demonstration.
- A clean-machine reproduction by a separate human user is pending. Automated
  reruns in the development environment must not be described as that test.
- Older snapshots can retain different row orders, which can affect heuristic
  tree search even at a fixed seed. Their results must not be silently
  regenerated under the new ordering policy. New-project comparisons require
  the same taxon headers, sequences, selection, settings and tool versions;
  matching a small test case is not a general guarantee across platforms or
  numerical environments.
- Public GitHub availability, a formal release, a DOI and external adoption are
  separate events. Check the release and archive records separately.

Before publicly promoting a stable release, run the documented example from a
clean checkout on each supported platform, retain the logs and failures, review
the repository for private data, and confirm permission to publish. Do not
publish research sequences or manuscripts just because the software is public.

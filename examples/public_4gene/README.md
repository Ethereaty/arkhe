# Public four-gene example

This example contains public INSDC nucleotide accession identifiers and frozen
annotated ENA records, with no unpublished research sequences. It
uses five polyclad taxa and four markers: mitochondrial COI and 16S, plus
nuclear 18S and 28S. `Cestoplana_rubrocincta` is declared as the outgroup.

The accession table supplies one stable `taxon_id` for all genes from the same
taxon. ARKHE therefore does not guess cross-gene sample mappings.

## Recommended: frozen native analysis demonstration

The [frozen input package](frozen_inputs/DATA_PROVENANCE.md) includes all 20 exact
accession versions, voucher/isolate checks, raw records and annotation-derived
extraction rules. It can be rebuilt without downloading records again.

From the repository root, with Python/Biopython and MAFFT, ClipKIT and IQ-TREE
available:

```bash
python3 examples/public_4gene/frozen_inputs/verify_offline.py \
  --output /tmp/arkhe-public-offline-check
python3 examples/public_4gene/run_validation.py \
  --output-root /tmp/arkhe-public-validation
```

The first output path must be new. The second command creates a fresh attempt
directory on every invocation; it does not overwrite an earlier attempt or
write runtime outputs into this source tree. `--mafft`, `--clipkit` and
`--iqtree` can select explicit installed executable paths. No tools are
installed and no global configuration is changed.

The runner prepares public project data and roles before creating the frozen
native schema-2 analysis through `analysis new`. It declares
`Cestoplana_rubrocincta` as the outgroup and `Amemiyaia_pacifica` as a
demonstration focal taxon. The latter is not a new-species claim. It then
executes `analysis resume` with code 9, GTR+G, 1,000 ultrafast bootstrap
replicates, one IQ-TREE thread and seed 24680, followed by a direct IQ-TREE
comparison using the same matrix, partitions and settings. MrBayes is not run.

Inspect `validation_summary.json`, `iqtree_comparison.json`, the full logs and
the project's frozen run documents. A technical pass requires agreement of
actual parameters, tree taxa/topology and reported likelihood, plus valid
current primary artifacts. Length/ambiguity warnings remain visible. A pass
is not an accuracy benchmark or an independent-user reproduction; see
[validation scope](../../docs/validation_scope.md).

For a second fresh project, rerun with the same options and add
`--compare-attempt /absolute/path/to/first/validation_summary.json`. The
comparison checks stable materialized inputs, matrix/partition hashes,
topology and likelihood across distinct projects. See the measured
[case study](../../docs/public_case_study.md) and
[reference output inventory](reference_outputs/SHA256SUMS).

## Legacy accession-download route

The original schema-1 download and workflow-template route remains below for
compatibility. It is separate from the frozen native demonstration above.

```bash
mkdir arkhe-public-example
arkhe init --project-root arkhe-public-example --name arkhe-public-example
arkhe config set-email you@example.org
arkhe add-accessions \
  --non-interactive \
  --project-root arkhe-public-example \
  --file examples/public_4gene/accessions.tsv \
  --accept-confirmed \
  --focal-taxon Amemiyaia_pacifica
```

The email is sent to NCBI Entrez as the required contact address. ARKHE
archives the returned GenBank records, annotation-derived feature
coordinates, accession metadata, review status, and formal FASTA inputs.
Batch import stops before writing formal FASTA if any requested record is not
annotation-confirmed. Use `--allow-partial` only after reviewing the audit
tables and accepting a deliberately incomplete dataset.

### Run the legacy template

Copy `workflow.template.json` to the project and replace
`REPLACE_WITH_PROJECT_ID` with the `project_id` shown by
`arkhe status --project-root arkhe-public-example`. Then run:

```bash
arkhe run \
  --non-interactive \
  --project-root arkhe-public-example \
  --workflow arkhe-public-example/workflow.json
```

The template is a technical release-validation run. IQ-TREE uses 1,000
ultrafast bootstrap replicates. MrBayes uses two independent runs, four chains
per run, and 2,000 generations. These short MrBayes settings test execution
and reporting; they are not publication settings and convergence is not
assumed.

# Taxon metadata and outgroup policy (Phase 2)

Phase 2 makes project-level `taxa.tsv` the source of truth for ingroup,
outgroup, focal, and unassigned taxa. It adds metadata validation and report
generation only. Final tree rooting remains deferred to Phase 7.

## Metadata schema

New projects receive a header-only `taxa.tsv`. The schema is:

```text
schema_version	taxon_id	display_name	role	focal	notes
1	Focal_taxon	Focal taxon	ingroup	yes	target species
1	Ingroup_taxon	Ingroup taxon	ingroup	no	none
1	Outgroup_A	Outgroup A	outgroup	no	none
```

Rules:

- `taxon_id` is the exact stable identifier used in FASTA, NEXUS, and tree files.
- Stable IDs start with an ASCII letter and contain only ASCII letters, numbers,
  and underscores.
- `display_name` is descriptive text used in reports and future iTOL labels. It
  is never substituted into sequence, NEXUS, or tree files.
- `role` is exactly one of `ingroup`, `outgroup`, or `unassigned`.
- `focal` is exactly `yes` or `no`.
- Duplicate and conflicting `taxon_id` rows are errors.
- A name beginning with `OUTGROUP_` has no special meaning. Role assignment is
  read only from the `role` column.

Every new TSV produced in this phase has an explicit `schema_version` column.

## Four-gene audit

Run the project audit without creating an analysis run:

```bash
python3 arkhe_cli.py --project-root /path/to/project --audit-taxa
```

The command audits the configured COI, 16S, 18S, and 28S FASTA files and writes:

```text
reports/
├── taxon_gene_matrix.tsv
├── ingroup_taxa.txt
├── outgroup_taxa.txt
├── focal_taxa.txt
├── unassigned_taxa.txt
└── taxon_metadata_validation_report.tsv
```

The same six files are written under the current run's `01_cleaned/` directory
when menu option 3 performs taxon overlap. `taxa.tsv` and all observed FASTA
files are hashed into that run's manifest.

The audit reports:

- FASTA IDs missing from `taxa.tsv`;
- metadata taxa absent from every configured FASTA;
- possible punctuation, spacing, or case variants without merging them;
- duplicate FASTA or metadata IDs;
- missing focal taxa;
- whether at least one biological outgroup has usable sequence;
- partial gene coverage for an otherwise usable outgroup;
- invalid or unavailable rooting references.

All-missing records containing only `N`, `-`, or `?` are not treated as usable
outgroup sequences.

## Biological outgroups and rooting reference

`biological_outgroups` is the complete ordered set of `role=outgroup` taxa in
`taxa.tsv`. `project.json` caches this set for project snapshots, but the TSV is
authoritative.

`rooting_reference` is separate and may be:

- one taxon ID, represented as a JSON string; or
- an outgroup clade, represented as a JSON list of taxon IDs.

Phase 2 validates this distinction but does not test clade monophyly or modify
trees. Those operations belong to Phase 7.

## MrBayes policy

The official MrBayes 3.2 manual states that the `outgroup` command allows one
taxon. The current official source also parses one command parameter:

- [MrBayes 3.2 manual source](https://github.com/NBISweden/MrBayes/blob/8819c865c3123f94467e4ca7af4467b31fdf230d/doc/manual/src/Manual_MrBayes_v3.2.tex#L5633-L5637)
- [MrBayes outgroup command source](https://github.com/NBISweden/MrBayes/blob/8819c865c3123f94467e4ca7af4467b31fdf230d/src/command.c#L12486-L12502)

TreeWeaver therefore applies this conservative policy:

- one available biological outgroup may produce one legal `outgroup Taxon;`;
- an explicitly selected single rooting reference may produce that command;
- multiple biological outgroups are never joined into one command;
- a multi-taxon rooting clade leaves the BI inference without an explicit
  MrBayes outgroup command and records post-inference rooting as pending;
- outgroup changes update only taxon metadata fields and cannot regenerate,
  replace, or alter partition models or MCMC parameters.

The safety checker rejects a manually supplied joined command such as
`outgroup A B;`. No topology constraint is created from role metadata.

## Scope limit

This phase does not add a GUI, accession download, species-delimitation method,
saturation method, clade-monophyly algorithm, or final tree-rooting algorithm.

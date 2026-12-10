# WorkflowPlanner and Artifact Registry (Phase 4 / 4.5)

Phase 4 turns the project menu's recommended-flow entry into a structured
planner. Phase 4.5 adds a project-scoped artifact registry so downstream steps
can reuse provenance-backed files without asking for their paths again.

This phase does not add a GUI, accession downloading, a new phylogenetic
method, saturation analysis, or parallel execution.

## Default workflow

```text
Input validation -> FASTA QC -> Taxon overlap -> MAFFT -> ClipKIT
                 -> Concatenation -> IQ-TREE -----\
                                  -> MrBayes ------+-> Rooting/comparison
                                                      -> Final report
```

IQ-TREE and MrBayes become independently ready after concatenation. ML-only
and BI-only rooting are represented separately; a full ML/BI comparison is not
complete until both required trees are valid. A report may be generated from
partial results, but `formal_complete_report` remains false.

DAMBE and COI123/COI12/COI3 remain in the advanced optional menu and are not
part of the default dependency graph.

## Step states

Every step has one of these explicit states:

- `NOT_STARTED`, `READY`, or `RUNNING`;
- `COMPLETED` or `COMPLETED_WITH_WARNINGS`;
- `FAILED` or `INTERRUPTED`;
- `STALE` when an input, relevant parameter, version, or lineage changed;
- `BLOCKED` when a scientific or data prerequisite is not satisfied.

Completion requires valid structured artifacts and provenance. A matching
file path alone is never a success signal. Results discovered from an older
TreeWeaver run require a successful step record, a matching manifest hash, a
non-empty/valid file, and a valid source lineage before they can be adopted.

## Planning output

Selecting `运行或继续推荐建树流程` for an existing run writes:

```text
runs/<run_id>/workflow_plan.json
runs/<run_id>/workflow_status.json
runs/<run_id>/artifact_registry.json
runs/<run_id>/artifact_index.tsv
runs/<run_id>/artifact_index.md
```

The JSON and TSV formats include `schema_version`. The plan records completed,
reusable, ready, stale, blocked, failed, interrupted, and planned steps; the
recommended next step; selected/candidate artifact IDs; fingerprints; warning
and blocking details; and source lineage.

The CLI shows the overall plan once. Choosing `开始执行` approves that plan;
the compatibility runner then uses project defaults and registered paths for
the four genes instead of repeating path, continue, per-gene-run, and
same-parameter questions. If a step produces no new valid artifact, automatic
continuation stops and directs the user to its status/log rather than looping.

## Artifact records and selection

Each artifact stores its type, primary/derived/audit class, gene, taxon scope,
project and run identity, path, hashes, producer, source IDs, parameters,
software/version, timestamps, status, stale reason, description, and intended
downstream steps.

Automatic selection filters by project, type, gene, scope, and valid status.
It rejects invalid lineages and ranks candidates deterministically by current
run, lineage validity, fingerprint provenance, creation record, and stable ID;
filesystem modification time alone is not used. When several choices remain,
the CLI adapter can select the recommendation, another registered artifact,
an external import, source inspection, or cancellation.

External imports are never trusted solely because they exist. Sequence imports
are checked for parseability, stable/unique taxon IDs, legal DNA characters,
equal alignment length when applicable, and optional consistency with the
taxa.tsv ID set. Failed validation produces a `failed` artifact.

## Invalidation boundaries

Old files are retained. Invalidation changes registry state only.

- sequence, taxon ID, MAFFT, ClipKIT, or concatenation changes propagate to
  the scientifically dependent downstream branch;
- IQ-TREE parameter changes do not invalidate MrBayes;
- MrBayes parameter/model changes do not invalidate IQ-TREE;
- role changes affect role-derived views, rooting/iTOL, and role-dependent
  reports, but not alignment or inference;
- display-name and focal changes affect presentation/highlight/report outputs,
  not phylogenetic inference.

Strict concatenation is blocked on differing taxon sets and never silently
falls back to allow-missing. The configured default remains allow-missing; the
interactive concatenation runner additionally writes `taxon_missingness.tsv`
and `gene_coverage.tsv` without deleting taxa.

## Current compatibility boundary

The planner and registry are non-interactive core modules. Existing scientific
runners remain compatibility wrappers. A protein-coding gene still requires
the already-established validated codon-preserving alignment and explicit
reading-frame/genetic-code state; the recommended runner refuses to substitute
ordinary nucleotide MAFFT output. Individual ML-only/BI-only rooting remains a
structured plan state when no compatible legacy handler is available. No final
rooting algorithm or new scientific method was added in this phase.

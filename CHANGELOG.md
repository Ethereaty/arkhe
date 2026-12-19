# Changelog

All notable changes to ARKHE are documented here.

## 0.7.1 (2026-12-19)

- Keep topology matching separate from MCMC diagnostics. Never promote an
  unconverged analysis after merging support labels. Preserve the reasons
  next to the tree and in status and reproducibility reports.
- Reject unsupported COI settings, misspellings and inactive options. Freeze
  defaults for partially specified modules. For new bPTP plans the default
  chain length is consistently 100,000, including partial overrides.
- Isolate ASAP, COI ML and bPTP outputs per attempt and check their origin,
  contents and sequence set before accepting a result. The new paths include
  an attempt directory. Read the registry instead of hardcoding a filename.
- Stabilize new COI input order across projects using taxon and sequence
  digest before the local ID. Historical snapshots keep their original order.
- Use one thread for AUTO on recognized sequential COI IQ-TREE builds.
- Constrain new IQ-TREE seeds to 1..2147483647. Record command and reported
  values separately. Retain frozen seeds on existing runs.
- Include the two missing repository metadata files in source distributions.

## 0.7.0 (2026-12-19)

Changes since the first public development build (0.7.0.dev1)

- Added two offline, single-marker examples from the European Nucleotide Archive. Five fruit fly records use invertebrate mitochondrial translation table 5 and five primate records use vertebrate mitochondrial table 2. Both workflows select the table from the annotations and run through tree inference. A mixed set requires an explicit choice. The primate run produced model-boundary warnings. These checks cover workflow execution, not the biological accuracy of the trees.
- Fixed cytochrome c oxidase subunit I (COI) recognition in mitochondrial records. Product names ending in subunit I or 1 now match without selecting subunits II or III.
- Fixed codon back-translation when MAFFT omits a terminal stop symbol. ARKHE now records and removes the terminal stop and its codon before protein alignment, preserving the original input and checks for internal stops.
- Removed the obsolete `--no-execute` option from the four-gene example so it can create an analysis again.
- Custom runs no longer receive an automatic recommendation for use as formal results, including when the metadata audit fails.
- Updated legacy prompts, error messages, summaries and saved resource labels to follow the selected interface language. The MrBayes preset menu now describes the preset sources without assuming a taxonomic group.

## Earlier development history

### Pre-publication usability review (2026-12-10)

- **Breaking:** COI no longer defaults to NCBI genetic code 9. The code is taken
  from consistent GenBank `/transl_table` annotations of the selected records,
  or must be given with `--genetic-code`; conflicting annotations require an
  explicit choice. Supported tables: 1, 2, 4, 5, 9, 13, 14, 21. An internal-stop
  check reports which supported tables give zero internal stops but never
  changes the selected table. Values already frozen in existing analyses are
  reused unchanged.
- `analysis resume` no longer enters interactive menus: failures print the
  failed step, reason and retry command and exit non-zero; required tools for
  the frozen workflow are checked before execution starts.
- The no-argument home screen starts with the analysis-first wizard; legacy
  commands remain available under `arkhe help legacy`.
- English output for create/show/resume no longer mixes in Chinese preset
  labels (some legacy interactive menus are still untranslated).
- `analysis show` lists requested and frozen effective settings separately.
- New `--outgroup TAXON`; analyses without an outgroup say how rooting is
  handled. New analyses default to the AUTO thread preset; `--no-execute`
  was removed.
- Raw, unaligned FASTA inputs are no longer warned for unequal lengths;
  length checks remain for declared alignments and report the marker.

### 0.7.0.dev1 integrity review (2026-09-05; not a public release)

- Accept numeric ribosomal marker identifiers in the analysis-first CLI, with
  canonical aliases and path/duplicate validation.
- Expose and validate multilocus presets, custom parameter JSON, genetic code,
  IQ-TREE resource limits and an explicit random seed. Custom values no longer
  silently fall back to TEST presets.
- Bind native resolved workflows to the frozen source, full graph, effective
  parameters and DatasetSnapshot at load and execution time; validate exact
  materialized marker sets, sequence mappings and reconstructed FASTA hashes.
- Recheck completed prerequisites of interrupted runs and validate COI source
  artifacts before/after tool execution. Keep native registered provenance
  distinct from legacy filename-based discovery.
- Preserve branch support by its unrooted taxon split when rerooting; refuse
  conflicting support annotations rather than moving labels to another branch.
  Check taxa, topology and pairwise tree distances during the operation.
- Freeze a stable header-based materialization order for newly created
  multilocus analyses. Historical snapshots retain their original ordering.
- Correct the ASAP default model spelling to the adapter's `K2P` interface.
  Real-provider acceptance of optional delimitation modules remains pending.
- Add a portable, frozen public five-taxon/four-marker source dataset and
  explicit application-facing validation boundaries.
- Synchronize development version metadata and ignore Finder `.DS_Store`
  metadata in the historical scientific-file checksum test.

### Added

- An analysis-first command surface: `arkhe analysis new|list|show|resume`.
- Native schema-2 `AnalysisInstance` records in the existing
  `runs/<analysis_id>/` layout, with a read-only adapter for schema-1 runs.
- A content-addressed Project specimen/sequence repository and immutable,
  per-analysis `DatasetSnapshot` with inclusion/exclusion evidence and hashes.
- Workflow semantics v2 with persisted DAG edges, independent sibling
  failures, terminal-state report finalizers, and explicit
  `BLOCKED_TOOL_MISSING`.
- A first-class Marker QC gate with per-sequence PASS/WARN/FAIL evidence,
  configurable genetic code and frame policy, length/ambiguity checks, and no
  automatic sequence exclusion.
- A `coi_barcode` workflow with independent p-distance, K2P, ASAP, and COI-tree
  branches.
- Transparent K80/K2P distance matrices, pairwise statistics, explicit
  pairwise-deletion policy, and undefined saturated-distance reporting.
- A local-only ASAP adapter with immutable command/version/output records and
  exploratory-only candidate-partition semantics.
- A strict COI IQ-TREE adapter and local bPTP adapter. bPTP accepts only the
  current AnalysisInstance's validated, branch-length-bearing COI tree.
- A partial COI barcode report that distinguishes completed, failed,
  tool-missing, and unselected nodes.

### Changed

- Project no longer means one four-marker phylogeny dataset: each analysis
  selects and freezes its own marker/specimen/taxon set.
- Existing Run semantics are upgraded to AnalysisInstance without adding a
  second execution-directory layer.
- Legacy workflow semantics v1, project files, run snapshots, and resume
  behavior remain available without automatic rewrite.
- Shared COI genetic-code primitives were extracted from the interactive
  application so Marker QC and codon-aware alignment use the same tables.
- Sequence and MAFFT invalidation now propagates into K2P, ASAP, and barcode
  artifacts.

### Scientific scope

- ASAP and bPTP outputs are hypotheses from one locus, never automatic
  taxonomic conclusions or replacements for morphology, vouchers, geography,
  and independent loci.

## 0.6.0 - 2026-07-26

### Added

- One installed `arkhe` entry for guided terminal use and non-interactive server execution.
- English default interface with optional Simplified Chinese and saved language settings.
- Fail-closed COI codon alignment, protein alignment, back-translation, and codon-aware trimming contracts.
- Hash-refreshed artifact reuse, interruption records, explicit retry, and structured error logs.
- Detailed environment categories including live MPI MrBayes verification state.
- Markdown, HTML, JSON, and TSV reproducibility outputs with actual parameters and commands.
- Explicit requested-versus-actual execution parameters and per-step timing records.
- Linux/macOS GitHub Actions regression matrix, Chinese README, and security guidance.
- MIT license, citation metadata, contribution guidance, and release documentation.

### Changed

- Full-auto concatenation now requires valid trimmed alignments for every configured gene.
- Protein-coding markers no longer receive a duplicate ordinary nucleotide MAFFT alignment.
- Failed MPI detection never silently falls back to serial MrBayes.
- Legacy project migration creates a checksummed metadata backup first.
- Legacy whole-second timestamps that cannot measure duration are reported as unknown instead of zero.

### Scientific scope at 0.6.0

- Species-delimitation methods such as ABGD and ASAP are not implemented in 0.6.0 and are reported as `NOT_RUN`.
- Technical completion, scientific QC, warnings, and MCMC convergence are reported separately.

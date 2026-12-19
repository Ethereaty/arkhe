# ARKHE reference

Full reference for commands, inputs, project layout, configuration and safety rules. For an overview, start with the [README](../README.md).

## Highlights

- Choose the scientific analysis first: multilocus phylogeny, COI barcode
  analysis, continuing an existing analysis, or project/data management.
- Keep specimens, taxa, and immutable sequence objects in a project repository.
- Freeze included and excluded sequences, exclusion reasons, selection rules,
  and input hashes in a per-analysis `DatasetSnapshot`.
- Start a project directly from NCBI accession numbers or existing FASTA files.
- Import accessions from pasted text, TXT, TSV, CSV, or XLSX files.
- Download and review GenBank records before they become formal project input.
- Generate standardized raw and cleaned FASTA files plus project-level `taxa.tsv` metadata.
- Configure ingroup, outgroup, and focal taxa through an interactive wizard.
- Run MAFFT, ClipKIT, IQ-TREE, and MrBayes through a project-scoped workflow.
- Process COI by translation, protein alignment, codon back-translation, and codon-aware trimming while keeping rDNA on the nucleotide route.
- Gate alignments with per-marker PASS/WARN/FAIL QC without silently deleting failed sequences.
- Run COI Marker QC, codon-aware alignment, p-distance, K2P, local ASAP,
  a COI ML tree, and local bPTP as explicit DAG nodes.
- Keep p-distance, K2P, ASAP, and the COI-tree branch independent: one failed
  sibling does not discard completed results.
- Allow bPTP to consume only the current AnalysisInstance's validated COI tree.
- Generate a partial report even when a selected optional tool is missing or a
  sibling node fails.
- Keep every analysis isolated in an immutable snapshot with status and provenance records.
- Resume unfinished analyses while rechecking completed prerequisites; rebuild
  only invalidated steps and their dependents from the frozen inputs.
- Run the same workflow non-interactively on Linux or a compute server.
- Generate Markdown, HTML, JSON, and TSV reproducibility reports containing actual parameters and commands.
- Open legacy numbered project layouts without rewriting existing results.
- Refuse unsafe project and output paths, including Python installation directories.

## Requirements

- Python 3.9 or later
- Biopython 1.85 or later, below 2.0
- External tools as required by the selected workflow:
  - MAFFT
  - ClipKIT
  - IQ-TREE
  - MrBayes
  - ASAP, only when selected in a COI barcode analysis
  - bPTP, only when tree-based delimitation is selected

Missing external tools do not prevent project creation or data import. Use
`arkhe preflight` to inspect the core phylogeny environment before starting an
analysis. Selected optional COI providers are also checked by their own DAG
nodes and become `BLOCKED_TOOL_MISSING` without blocking sibling results.

ARKHE 0.7.1 supports macOS and Linux. WSL2 is expected to work
when ARKHE and every external tool are installed inside WSL, but WSL2 has not
yet passed the formal release-validation matrix. Native Windows is not
currently supported.

See [Linux, server, and WSL2 use](linux_wsl.md) for installation,
batch-mode, path, and MPI validation guidance.

## Installation

From a local checkout:

```bash
python3 -m pip install .
```

For a user-level installation:

```bash
python3 -m pip install --user .
```

Verify the installed command:

```bash
arkhe --version
arkhe --help
```

ARKHE does not bundle MAFFT, ClipKIT, IQ-TREE, MrBayes, MPI, or BLAST. Those programs retain their own licenses and installation requirements.

### Analysis workflows

The multilocus workflow remains focused on QC, alignment, trimming,
concatenation/partitioning, IQ-TREE, MrBayes, rooting, and reporting.

The `coi_barcode` workflow is an explicit branchable DAG:

```text
DatasetSnapshot -> input validation -> Marker QC -> COI-aware alignment
                                                |-> p-distance ---------|
                                                |-> K2P ----------------|
                                                |-> ASAP ---------------|-> barcode report
                                                `-> COI ML tree -> bPTP-|
```

K2P and ASAP are siblings; bPTP depends on the COI tree, not on K2P. K2P uses
pairwise deletion for non-ACGT sites and reports distances outside the
mathematical domain as undefined instead of inventing a finite value. ASAP and
bPTP run locally. Their partitions are labelled exploratory single-locus
hypotheses and never constitute an automatic taxonomic conclusion. ABGD is a
reserved extension interface, not a silently substituted implementation.

## Quick Start

Start with the analysis goal:

```bash
arkhe analysis new
```

The wizard asks in this order:

```text
analysis type -> analysis goal -> create/select project
              -> select Dataset -> select modules -> create AnalysisInstance
```

For scripting, use `arkhe analysis new --help`. The no-argument `arkhe`
home opens the same wizard. Compatibility commands are listed by `arkhe help legacy`
so 0.6 projects and established scripts are not rewritten implicitly.

For native multilocus analyses, set `--iqtree-preset`, `--mrbayes-preset`,
`--mafft-preset`, `--resource-preset`, and `--genetic-code` explicitly when
needed. COI FASTA requires an explicit translation table; annotated accession imports can supply it. `--parameters settings.json` accepts validated custom settings;
custom IQ-TREE/MrBayes values select `CUSTOM` automatically. Conflicting named
presets and custom values are rejected, not silently ignored. Defaults remain
technical `TEST` settings, not publication recommendations. Review the
displayed effective settings and `workflow.resolved.json` before resuming an
analysis. `analysis new` creates the frozen analysis without executing it;
use `analysis resume` to run it.

For a rooted phylogeny, pass `--outgroup TAXON` using an ID included in the
selected dataset. Without an outgroup Arkhe does not root ML trees; the
MrBayes preparation step requires an outgroup. Arkhe does not choose one for you.

The interface defaults to English. On the first real interactive launch, when no language preference exists, ARKHE asks for English or Simplified Chinese and saves the choice. Change it later with:

```bash
arkhe config set-language en
arkhe config set-language zh-CN
```

Use `--lang en` or `--lang zh-CN` for one invocation. Non-interactive execution never waits for language selection and defaults to English unless a language was explicitly configured.

## Command Overview

| Command | Purpose |
|---|---|
| `arkhe analysis new` | Choose an analysis goal, project, Dataset, and workflow modules |
| `arkhe analysis list` | List legacy runs and native AnalysisInstances |
| `arkhe analysis show ID` | Inspect one AnalysisInstance and DatasetSnapshot |
| `arkhe analysis resume [ID]` | Continue an existing analysis |
| `arkhe` | Open the analysis home |
| `arkhe preflight` | Check Python, dependencies, and external tools without writing files |
| `arkhe config` | Show or manage user configuration |
| `arkhe tools install` | Open tool management; the built-in installer currently covers MPI MrBayes |

### Server and batch execution

Interactive setup and batch execution use the same `ResolvedWorkflow` and `WorkflowExecutor`; there is no second analysis implementation.

After creating an analysis, use the ID printed by `analysis new`. To retry after correcting a failure:

```bash
arkhe analysis resume RUN_ID \
  --non-interactive \
  --project-root /data/my_project \
  --retry-failed
```

Batch mode never prompts. It returns a non-zero exit code when a scientific decision, explicit pause, missing dependency, interruption, or failed step requires attention. Serial MrBayes fallback is disabled unless a newly created batch run explicitly includes `--allow-serial-mrbayes`; any fallback is recorded in the immutable workflow and report.

At interactive prompts:

- `q`, `quit`, or `exit` exits safely;
- `0` cancels the current action or returns to the previous menu;
- `Ctrl-C` exits without a Python traceback.

## Input Formats

### NCBI accessions

ARKHE accepts accessions pasted directly or imported from text and spreadsheet files. Plain one-accession-per-line files do not require a header. In CSV, TSV, or XLSX tables, an `accession` column may appear in any position.

NCBI Entrez requests require a contact email. It can be saved once with:

```bash
arkhe config set-email researcher@example.org
```

### Existing FASTA files

ARKHE can import individual FASTA files or scan a directory for filenames matching `COI`/`CO1`/`COX1`, `16S`, `18S`, and `28S`. The complete batch is validated before project files are changed.

Additional focal-taxon sequences can be added later from the project home screen. A single prompt accepts a parent directory, one FASTA path, or several paths pasted or dragged in together. Directory import scans the selected directory and one level of subdirectories; multiple files assigned to the same gene are combined. If a filename does not identify the gene unambiguously, ARKHE asks the user to assign it instead of guessing. Invalid paths and FASTA validation errors stay inside the import workflow, and previously downloaded project data is preserved.

Taxon identifiers must be consistent across genes:

```fasta
>Focal_taxon
ATGACTGACCTAGCTAGCTA
>Outgroup_A
ATGACCGACCTAGCTAGCTA
```

For records from the same organism but different accessions, ARKHE asks whether they should share a taxon ID instead of merging them silently.

## Project Layout

New projects use a small, user-facing directory structure:

```text
project/
|-- .arkhe_project
|-- project.json
|-- taxa.tsv
|-- repository/
|   |-- objects/sha256/
|   |-- revisions/
|   `-- current.json
|-- input/
|   |-- accessions/
|   |-- raw/
|   `-- cleaned/
|-- workflows/
|-- runs/
|-- results/
`-- logs/
```

Each analysis is stored under the existing `runs/<analysis_id>/` directory.
There is no extra `Analysis/Run` hierarchy: the former Run is now the
`AnalysisInstance`. Native instances contain `run_config.json` schema 2,
`dataset_snapshot.json`, materialized run-local inputs, workflow source and
resolved DAG documents, temporary files, logs, status, artifacts, and reports.
Legacy schema-1 run snapshots remain read-only compatible and resumable through
the v1 executor.

A step is not considered complete merely because a file exists. ARKHE records status, content hashes, upstream lineage, parameters, commands, and validated outputs. If an input or registered output changes, downstream artifacts become stale instead of being silently reused. Failed or interrupted attempts preserve earlier valid results and keep structured error records under `logs/errors/`.

Files under `input/cleaned/` have normalized headers and sequence formatting. The name does not imply that they have passed translation checks, alignment review, or downstream scientific QC.

Legacy projects containing numbered directories such as `00_raw`, `06_concat`, `07_iqtree`, and `08_mrbayes` remain readable. ARKHE requires recognizable project evidence before adopting a legacy directory; an unrelated directory named `runs` is not treated as a project.

## Environment Check

Both forms are equivalent:

```bash
arkhe preflight
arkhe --preflight
```

Preflight is strictly read-only. It does not create a project, run ID, `runs/` directory, log, state file, report, or pipeline output.

Exit codes:

| Code | Meaning |
|---|---|
| `0` | Python, Biopython, and all supported external tools are available |
| `1` | A dependency is missing, incompatible, unverified, unable to execute, or affected by permissions |
| `2` | The user configuration is invalid |

## Configuration and Tool Discovery

User configuration is stored outside the installed package:

- macOS: `~/Library/Application Support/ARKHE/config.json`
- Linux: `$XDG_CONFIG_HOME/arkhe/config.json`, defaulting to `~/.config/arkhe/config.json`

Tool discovery follows this order:

1. an explicit path in the user configuration;
2. the ARKHE user tools directory;
3. the current `PATH`;
4. `/opt/homebrew/bin`;
5. `/usr/local/bin`.

Configure an existing executable with:

```bash
arkhe config set mafft /path/to/mafft
arkhe config set clipkit /path/to/clipkit
arkhe config set iqtree /path/to/iqtree2
arkhe config set mrbayes /path/to/mb
```

Remove an override with:

```bash
arkhe config unset mafft
```

`arkhe tools install` currently provides an installation workflow only for MPI-enabled MrBayes. It does not silently install MPI runtimes, use `sudo`, or modify system package managers.

`arkhe preflight` distinguishes an MPI MrBayes executable that was merely detected from one that passed a live smoke test. If the status is `AVAILABLE_UNVERIFIED`, run:

```bash
arkhe tools validate-mrbayes
```

ARKHE does not silently switch to serial MrBayes when MPI validation fails.

## Safety Model

ARKHE treats the current working directory as the default project candidate. It never infers a project root from the location of the Python package.

Project, configuration, tool, run, log, workflow, report, and result writes are rejected when they target:

- `site-packages` or `dist-packages`;
- Python framework directories;
- the ARKHE installation directory;
- protected system directories;
- a location reached through a project-internal symbolic link that escapes the project root.

Installing ARKHE with `pip` naturally places the application code in Python's package directory. Runtime project data is never stored there.

## Advanced Compatibility Interface

Existing automation can continue to use:

```bash
arkhe --project-root PATH
arkhe --input-dir PATH
arkhe --resume [RUN_ID]
arkhe --project-info
arkhe --list-runs
arkhe --run-info RUN_ID
arkhe --audit-taxa
arkhe --preflight
```

`--project-info`, `--list-runs`, and `--run-info` are read-only inspection operations.

Existing scripts remain supported; see `arkhe help legacy`.

## Reproducibility and Scientific Review

ARKHE records project configuration, run snapshots, software commands, versions, timestamps, exit codes, hashes, and generated artifacts. These records support reproducibility but do not replace scientific review.

After the reporting step, `runs/<run_id>/reports/` contains:

- `reproducibility_report.md` — readable run summary;
- `reproducibility_report.html` — portable browser report;
- `reproducibility_report.json` — complete machine-readable record;
- `parameter_summary.tsv`, `command_history.tsv`, `software_versions.tsv`, model, convergence, and input-provenance tables.

The report separates technical execution, basic scientific QC, warnings, MCMC convergence, and formal-result suitability. Species delimitation is not part of the multilocus phylogeny workflow and remains `NOT_SELECTED` there. A `coi_barcode` AnalysisInstance can run local ASAP and bPTP and records every partition as a single-locus hypothesis rather than a taxonomic conclusion.

Requested/resolved settings and values observed during actual execution are
reported separately. For example, an IQ-TREE resource request may use
automatic selection while the actual command and log report one effective
thread. New runs record start, end, and duration for each workflow step.
Legacy whole-second timestamps that cannot support a real duration are marked
as not measurable instead of being reported as zero seconds.

In particular:

- successful process completion does not prove that an analysis is biologically valid;
- COI translation, reading frame, genetic code, and codon phase must be checked;
- taxon overlap and missing-data reports must be reviewed;
- MrBayes results require independent inspection of ASDSF, PSRF, ESS, and trace behavior;
- inferred trees and rooting choices must be evaluated in the biological context of the study.

## Development and Validation

Run the complete test suite with:

```bash
python3 -m unittest discover -s tests -p 'test_*.py'
```

Verify the source inventory on macOS with:

```bash
shasum -a 256 -c SHA256SUMS
```

The validation suite covers the interactive CLI, accession and FASTA input, environment checks, project-root safety, legacy projects, advanced arguments, Homebrew tool discovery, immutable run state, and symbolic-link escape protection.

The repository CI workflow runs the regression suite on current GitHub-hosted
runners: macOS with Python 3.9 and 3.12, Linux with Python 3.10 and 3.12. External scientific-tool
execution is validated separately because CI does not silently install MAFFT,
ClipKIT, IQ-TREE, MrBayes, or MPI.

## Citation and License

Citation metadata is provided in [`CITATION.cff`](../CITATION.cff). Cite the exact ARKHE version used and, when the repository is publicly archived, its release DOI.

ARKHE is released under the [MIT License](../LICENSE). The software is a research workflow tool and does not guarantee that an analysis is scientifically valid or suitable for publication without researcher review.


## Reliability changes in 0.7.1

The barcode branch accepts only `pairwise_deletion_non_acgt` for p-distance
and K2P. Unknown keys and inactive module settings fail before project creation.
For the module `coi_ml_tree`, the parameter object is `coi_tree`. Use
`model`, `threads` (positive or AUTO), `ufboot` (0 or at least 1000), `seed`
and `executable`. A selected bPTP node activates its tree prerequisite.
A partially specified bPTP request now receives the same defaults as an
empty request. Review the frozen chain length before running.

ASAP, COI tree and bPTP run in new `attempt-*` subdirectories. Follow the
workflow's artifact IDs to registered paths. A failed retry leaves previous
files intact. The ASAP adapter expects `<alignment name>.Partition_1.csv`
and validates every rank against the alignment. Each row must have a sequence
ID and a positive integer group. A successful exit alone never supplies a
partition. A provider that only emits SPART needs a separate adapter.

For ML+BI runs inspect `support_interpretation.txt` alongside the merged tree.
Use the raw diagnostic values for scientific interpretation. The IQ-TREE
command seed and reported seed are distinct fields in the execution report.
A missing reported value remains unverified. Old workflows retain their
original parameters. If a legacy barcode policy was unsupported, use
`analysis show` to inspect it and create a corrected analysis with a new ID.
No existing report is retroactively certified by upgrading ARKHE.

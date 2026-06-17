# TreeWeaver

TreeWeaver is a reproducible Python command-line pipeline for multi-gene
phylogenetic analysis. It is designed for molecular phylogenetics projects
across many organism groups that need a transparent workflow from user-prepared
FASTA files to alignment, trimming, concatenation, maximum-likelihood
inference, Bayesian inference, and method-summary reporting.

The pipeline is intentionally interactive. It prints the exact external
commands before running them, records key settings, and avoids making biological
decisions for the user. TreeWeaver does not choose outgroups, delete taxa,
interpret DAMBE saturation tests, or decide how to explain weakly supported
nodes.

## Features

- FASTA quality checks and NEXUS-safe header cleaning
- Taxon overlap summaries across genes
- MAFFT alignment runner
- ClipKIT trimming runner
- Manual DAMBE saturation-note recording
- Optional COI third-codon-position removal
- Multi-gene concatenation with partition files
- IQ-TREE runner with four presets plus custom mode
- MrBayes NEXUS generation and non-destructive checked NEXUS safety checks
- ML/BI support merging helper
- Chinese methods summary and machine-readable run summary
- Environment and external-software preflight check

## Repository Contents

This GitHub display version intentionally contains only source and
documentation files:

```text
README.md
TreeWeaver.py
phylo_config.example.json
.gitignore
LICENSE
docs/usage_zh.md
```

No real sequence data, tree files, logs, unpublished or sensitive biological
data, or generated analysis outputs are included.

## Requirements

- Python 3.10 or newer
- MAFFT
- ClipKIT
- IQ-TREE 2 or 3
- MrBayes

On a Linux server, load existing modules or activate a user-owned conda
environment before running TreeWeaver. Do not run long IQ-TREE or MrBayes jobs
on a login node unless your server policy explicitly allows it.

## Quick Start

Clone the repository and enter the project directory:

```bash
git clone <your-repository-url>
cd TreeWeaver
```

Create a local config file from the example:

```bash
cp phylo_config.example.json phylo_config.json
```

Run the pipeline:

```bash
python TreeWeaver.py
```

At startup, TreeWeaver shows the current path and external-tool configuration.
Choose:

- `y` to confirm and continue
- `n` to edit paths or commands
- `q` to quit

Use menu option `0` to check whether Python, MAFFT, ClipKIT, IQ-TREE, MrBayes,
and common server tools are available. If required software is missing,
TreeWeaver can print suggested `conda` or `mamba` commands and will only attempt
installation after explicit confirmation.

## Typical Workflow

```text
0. Check environment and external software
1. Initialize project folders
2. FASTA QC and header cleaning
3. Taxon overlap check
4. Run MAFFT
5. Run ClipKIT
6. Record DAMBE saturation-test notes
7. Generate COI12 by removing third codon positions
8. Concatenate gene matrices
9. Generate MrBayes NEXUS file
10. Run IQ-TREE
11. Run MrBayes
12. Merge ML/BI support values
13. Generate final method summary and archive
14. Exit
```

Each external command is printed before execution. Intermediate and final
analysis files are retained by default in the local working directory, but they
are excluded from the GitHub repository by `.gitignore`.

## IQ-TREE Presets

TreeWeaver provides four common IQ-TREE presets and a custom mode:

- Quick test: `-B 100`
- Draft analysis: `-B 1000`
- Standard formal analysis: `-B 1000 -bnni`
- High-intensity formal analysis: `-B 5000 -bnni`, with an option to use 10000
- Custom: choose `-B` or `-b`, replicate count, `-bnni`, threads, model, and
  additional IQ-TREE arguments

The final IQ-TREE command and selected settings are written to the run summary.

## MrBayes Safety

Before MrBayes execution, TreeWeaver creates a checked NEXUS file instead of
overwriting the input NEXUS file. The safety check covers:

- `#NEXUS` header
- data block and `datatype=dna`
- `ntax` and `nchar`
- taxon-name safety and taxon-name mapping
- DNA character validation
- partition `CHARSET` ranges and overlap
- MrBayes block commands and order
- burnin settings

Unsafe taxon names are mapped to safe labels in `taxon_name_mapping.tsv`.

## Output Summaries

TreeWeaver can generate:

- `methods_summary.md`
- `run_summary.json`
- draft Chinese and English methods text

These files are intended as analysis records and manuscript-methods starting
points. Users must manually verify software versions, models, convergence
diagnostics, outgroup choice, taxon sampling, and biological interpretation.

## Data Policy

Do not commit:

- raw or cleaned FASTA files
- unpublished or sensitive biological data
- generated NEXUS, tree, log, or summary outputs
- local `phylo_config.json`
- server job logs

Use `phylo_config.example.json` as the public template and keep local paths in
your private `phylo_config.json`.

## License

This project is licensed under the MIT License. See `LICENSE`.

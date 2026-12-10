# Linux, server, and WSL2 use

ARKHE uses the same installed `arkhe` command and immutable workflow on macOS,
Linux workstations, Linux servers, and WSL2. There is no separate server
analysis implementation.

## Supported and validated scope

- Native Linux is a supported target.
- The pure-Python regression suite runs in repository CI on Linux and macOS.
- A historical Linux x86_64 server acceptance verified real IQ-TREE and an
  eight-process MPI MrBayes build; its exact evidence is retained in
  `docs/phase5_6_server_mpi_validation.md`.
- The complete ARKHE 0.6.0 four-gene release-validation run was performed on
  macOS.
- WSL2 is expected to work as a Linux environment, but ARKHE 0.6.0 has not yet
  passed a dedicated WSL2 host validation. Native Windows is unsupported.

These statements intentionally separate code-path coverage from real
external-tool and host validation.

## Installation

Create a Python environment inside Linux or WSL2, then install ARKHE from the
checkout or wheel:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install /path/to/arkhe_phylo-0.6.0-py3-none-any.whl
arkhe --version
arkhe preflight
```

Install MAFFT, ClipKIT, IQ-TREE, MrBayes, BLAST, and MPI through the method
approved for that server or Linux distribution. ARKHE does not silently use
`sudo`, change environment modules, or modify a system package manager.

If a tool is not on `PATH`, record its executable explicitly:

```bash
arkhe config set mafft /path/to/mafft
arkhe config set clipkit /path/to/clipkit
arkhe config set iqtree /path/to/iqtree
arkhe config set mrbayes /path/to/mb
```

For MPI MrBayes, detection alone is not sufficient:

```bash
arkhe tools status
arkhe tools validate-mrbayes
```

`MPI_MRBAYES_VERIFIED` means that ARKHE matched the MPI compiler and launcher,
identified an MPI-enabled MrBayes executable, and completed a real
multi-process smoke test. ARKHE does not silently fall back to a serial build.

## Non-interactive execution

Batch mode never asks for language or scientific decisions:

```bash
arkhe run \
  --non-interactive \
  --lang en \
  --project-root /data/project \
  --workflow /data/project/workflows/analysis.json
```

Resume a failed or interrupted run after correcting the reported cause:

```bash
arkhe resume RUN_ID \
  --non-interactive \
  --lang en \
  --project-root /data/project \
  --retry-failed
```

Run preflight in the same login shell, environment module set, container, or
scheduler allocation that will execute the analysis. A tool visible on the
login node may not be visible inside a batch job.

## WSL2 notes

- Install Python, ARKHE, MPI, and all scientific tools inside WSL2. Do not mix
  Linux ARKHE with native Windows tool executables.
- Prefer a project under the WSL Linux filesystem, such as
  `/home/user/projects`, for large alignments and many small log/state files.
- Windows drives are mounted under paths such as `/mnt/c/...`; permissions,
  symbolic links, metadata behavior, and I/O performance can differ.
- Use Linux paths in workflow and configuration files.
- Validate the final WSL2 environment with `arkhe preflight` and
  `arkhe tools validate-mrbayes` before a formal run.

## Scientific result boundary

Successful batch exit, cached-step reuse, or MPI completion is technical
evidence. Formal use still requires review of sequence QC, COI translation and
codon phase, alignments, trimming, missing data, partition/model results,
rooting, support values, and MrBayes ASDSF/PSRF/ESS/trace behavior.

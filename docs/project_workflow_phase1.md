# Project and run persistence (Phase 1)

Phase 1 adds persistent project configuration without changing the existing
scientific functions or the 14-option analysis menu.

## Storage boundaries

```text
project_root/
├── project.json
├── taxa.tsv                 # project taxon metadata, implemented in Phase 2
├── input/
├── runs/
│   └── <run_id>/
│       ├── run_config.json
│       ├── status.json
│       ├── manifest.json
│       ├── logs/
│       └── tmp/
└── reports/
```

`project.json` is the editable, long-lived project configuration. Its paths are
stored relative to the project whenever possible, and `project_root` is stored
as `.` so moving the whole project does not embed the old machine path.

`run_config.json` is an immutable snapshot made when a run is created. It
contains the full project snapshot, its SHA-256 fingerprint, the run input
directory, and explicit overrides. Opening or listing a run never writes this
file. A fingerprint mismatch is rejected instead of silently using a modified
snapshot.

The existing run-level `project_state.json`, `status.json`, and `manifest.json`
remain in place for compatibility. Resuming a run does not reset an existing
status or manifest. Session logging and final manifest hashing continue in the
same run because `--resume` is an explicit request to continue it.

## Project schema

`project.json` schema version 1 stores:

- project name and portable root;
- ordered gene names, marker types, and input files;
- taxon metadata path, focal taxa, biological outgroups, and rooting reference;
- existing MAFFT, ClipKIT, concatenation, IQ-TREE, and MrBayes defaults;
- thread and random-seed policy;
- latest run ID and timestamps;
- reserved `input_sources` and `accession_table` fields without a downloader.

Both `schema_version` and `project_schema_version` are written explicitly.
JSON replacement is atomic to avoid partially written project or run records.

## Commands

Create a project and a new run:

```bash
python3 arkhe_cli.py \
  --project-root /path/to/project \
  --input-dir /path/to/project/input \
  --project-name FourGeneProject
```

Resume the latest or a selected run:

```bash
python3 arkhe_cli.py --project-root /path/to/project --resume
python3 arkhe_cli.py --project-root /path/to/project --resume <run_id>
python3 arkhe_cli.py --resume
```

The final form uses the most recent project recorded in the machine-local
registry. The registry stores paths only and is not scientific provenance.

Read-only inspection:

```bash
python3 arkhe_cli.py --project-root /path/to/project --project-info
python3 arkhe_cli.py --project-root /path/to/project --list-runs
python3 arkhe_cli.py --project-root /path/to/project --run-info <run_id>
```

## Legacy projects

When a project has `runs/` but no `project.json`, starting or resuming it creates
project-level metadata from the latest readable `project_state.json`. Existing
run files are not rewritten. Runs without `run_config.json` remain marked as
legacy and can still be explicitly resumed.

## Interactive launcher

Phase 3 now exposes these project capabilities through the no-argument
interactive launcher. Opening, viewing, and managing projects are project-level
operations and do not create a run. See `docs/startup_menu_phase3.md` for the
menu hierarchy and compatibility behavior.

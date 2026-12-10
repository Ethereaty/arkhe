# ARKHE Development and Release boundary

The existing `Arkhe/` directory is the authoritative Development workspace.
The sibling `ARKHE Release/` directory is an independently runnable user
distribution assembled from the tested Development runtime.

Release contains the complete `arkhe/` Python package because the application
imports all package modules directly or exposes them through its public API.
It also contains `requirements.txt`, portable `phylo_config.json`, packaging
metadata, a user README, and `SHA256SUMS`.

Release intentionally excludes Development-only material:

- `tests/` and test fixtures;
- `docs/` migration, validation, and architecture records;
- `backups/` and former-name historical files;
- `provenance/` maintenance evidence;
- development wrappers, logs, caches, and generated run directories;
- `DEVELOPMENT.md` and the long-form maintenance tutorials.

The module `arkhe/provenance_reports.py` remains in Release because it is
runtime code that generates reproducibility reports for each analysis. It is
not a historical provenance artifact.

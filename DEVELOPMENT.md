# ARKHE Development

This directory is the complete maintenance workspace. It intentionally keeps
the runtime package together with tests, validation fixtures, historical
backups, migration notes, and provenance evidence.

## Development commands

```bash
python3 -m arkhe --help
python3 -m unittest discover -s tests -p 'test_*.py'
```

After the source is frozen, generate the source inventory before building
because the sdist includes that inventory:

```bash
python3 -m pip install build
python3 scripts/generate_checksums.py source
python3 -m build
python3 scripts/generate_checksums.py dist
```

`SHA256SUMS` inventories the source tree while excluding generated build
directories. `dist/SHA256SUMS` covers only the wheel and source archive and
uses paths relative to `dist/`, so a downloaded release bundle can be checked
independently:

```bash
(cd dist && shasum -a 256 -c SHA256SUMS)
```

`arkhe_cli.py` remains a thin script wrapper for existing invocations. New
entry-point work should target `arkhe.main:main` and `python -m arkhe`.

## Release boundary

The wheel is the minimal end-user runtime. The source distribution is
deliberately the complete auditable maintenance source and therefore includes
tests, fixtures, documentation, migration backups, and provenance notes.
Neither archive includes external validation projects or user research data.

Before making the repository or source distribution public, review historical
validation documents and provenance notes for unpublished study details and
local-machine identifiers. Do not remove compatibility readers or test
evidence merely to make the archive look smaller.

The runtime module `arkhe/provenance_reports.py` is application code that
generates reproducibility reports and belongs in both archives.

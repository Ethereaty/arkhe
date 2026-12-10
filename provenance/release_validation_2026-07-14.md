# ARKHE Release validation - 2026-07-14

## Development

- `python3 -m arkhe --help`: passed.
- `python3 arkhe_cli.py --help`: passed.
- `python3 -m unittest discover -s tests -p 'test_*.py'`:
  `Ran 318 tests in 13.252s`, `OK`.
- Global interactive exit coverage: `q`, `quit`, and `exit` bypass operation
  error handlers and terminate without a traceback.
- Headerless TXT/TSV/CSV accession lists and legacy metadata tables are both
  covered by the test suite.
- Forbidden former-package import searches: 0 matches for each required
  pattern.

## Release

- Assembled independently under sibling directory `ARKHE Release/`.
- Contains no `tests/`, `docs/`, `backups/`, or maintenance `provenance/`.
- Contains no former-name files.
- SHA-256 verification: all 34 entries passed.
- Clean-download simulation used a newly created temporary directory, empty
  HOME, empty PYTHONPATH, and bytecode writing disabled.
- Exact `python -m arkhe --help`: passed without third-party packages loaded.
- Interactive clean-room `q` and `exit`: exit code 0, no traceback, and no
  project or run created.
- Headerless three-accession file: parsed exactly three records.
- A wheel built from the Release source installed into a clean virtual
  environment as package `arkhe-phylo 0.5.5`.
- Installed console command `arkhe --help`: passed.

Biopython remains a real analysis dependency listed in both packaging metadata
and `requirements.txt`. It is now imported only when GenBank parsing or NCBI
retrieval is used, so basic help remains available before dependency setup.

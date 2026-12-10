# Contributing to ARKHE

ARKHE welcomes focused bug reports, reproducibility improvements, documentation corrections, and well-tested workflow changes.

## Before proposing a change

1. Describe the scientific or usability problem and provide a minimal reproducible example.
2. Do not include unpublished or personally identifiable sequence data.
3. State the ARKHE version, operating system, Python version, external-tool versions, command, error code, and log path.
4. Keep changes localized. Scientific behavior changes require regression tests and an explanation of their methodological consequences.

## Development checks

```bash
python3 -m unittest discover -s tests -p 'test_*.py'
python3 -m arkhe --help
python3 -m arkhe preflight
```

MAFFT integration tests on macOS need normal access to `/dev/stderr`; restrictive sandboxes may block that path even when MAFFT itself is healthy.

## Scientific integrity

- Never silently edit biological sequence content.
- Preserve original input, commands, parameters, stdout, stderr, and traceback.
- Do not describe technical execution as scientific validation.
- New scientific methods must document assumptions, reference implementations, expected outputs, and acceptance criteria.

By contributing, you agree that your contribution is licensed under the MIT License.

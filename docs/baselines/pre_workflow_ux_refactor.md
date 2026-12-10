# Pre-workflow UX refactor baseline

- Baseline commit: `4721fdf234c398556156107e26fc83b8f2cdfcc2`
- Baseline branch: `fix/core-correctness`
- Protection tag: `pre-workflow-ux-refactor`
- Development branch: `feature/project-workflow`
- Working tree before refactor: clean
- Baseline test command: `python3 -m unittest discover -s tests -q`
- Baseline result: 41 tests passed
- TreeWeaver.py size: 9602 lines

## Existing launch behavior

1. `main()` parses `--project-root`, `--input-dir`, and optional `--run-id`.
2. A missing `run_id` is generated automatically.
3. `prepare_project_context()` always creates a new `runs/<run_id>/` directory.
4. `status.json`, `manifest.json`, and `project_state.json` are initialized inside that run.
5. The 13 analysis actions are presented as one flat menu.
6. An existing run cannot be opened without colliding with `exist_ok=False` directory creation.

## Existing run output layout

```text
project_root/
└── runs/
    └── <run_id>/
        ├── project_state.json
        ├── status.json
        ├── status_report.txt
        ├── manifest.json
        ├── preflight.json
        ├── preflight_report.txt
        ├── logs/
        ├── tmp/
        ├── 01_cleaned/
        ├── 02_mafft/
        ├── 03_clipkit/
        ├── 04_saturation_notes/
        ├── 05_codon_processing/
        ├── 06_concat/
        ├── 07_iqtree/
        ├── 08_mrbayes/
        └── 09_final_tree/
```

## Four-gene golden fixture

`tests/fixtures/workflow_baseline_4gene/` contains synthetic COI, 16S, 18S, and 28S alignments. No unpublished or biological study sequence is included. The fixture captures deterministic current behavior for:

- taxon overlap reporting;
- allow-missing concatenation;
- four-gene partition coordinates;
- missing-partition filling with `N`;
- MrBayes NEXUS generation with four explicit models and one outgroup;
- IQ-TREE command generation using the existing formal-common preset shape.

The fixture intentionally does not run MAFFT, ClipKIT, IQ-TREE, or MrBayes.

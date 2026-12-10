# Phase 5.5 validation

## Scope and isolation

Validation was performed in the independent directory:

`分类学项目/ARKHE_phase5_5_VALIDATION`

The Phase 4.75 and Phase 5 validation projects were read only. SHA-256 inventories were captured before and after Phase 5.5 acceptance: all 3,565 Phase 4.75 files and all 3,583 Phase 5 files were unchanged. The inventories and machine-readable result are stored under the independent validation directory's `reports/` folder.

The first independent attempt is preserved as `ARKHE_phase5_5_VALIDATION_failed_attempt_1`. It correctly failed because IQ-TREE 3 required explicit `-st DNA` for the copied partitioned FASTA. The corrected run did not overwrite that evidence.

## Automated tests

- Baseline before Phase 5.5: 238 tests.
- Phase 5.5 total: 287 tests.
- New tests: 49.
- Result: `Ran 287 tests ... OK`.
- Python compilation and `git diff --check`: passed.

The tests cover ARKHE/legacy entry points and markers, all five IQ-TREE settings, actual-thread parsing without guessing, MPI family/version/root/architecture checks, MPI-vs-serial startup evidence, successful and failed subprocess smoke fixtures, executable-hash invalidation, user tool manifests, 8-process calculation, serial fallback policy, shared tools across projects, and absence of global scheduling files. The MPI subprocess fixture is a parser/control-flow test; it is not reported as a live MPI validation.

## Real ARKHE and IQ-TREE acceptance

- `arkhe --version`: return code 0; ARKHE and legacy name shown.
- `python3 arkhe_cli.py --help`: return code 0; native package import succeeds.
- New project: `.arkhe_project` created and `application_name=ARKHE`.
- Legacy copy: opened with the same `project_id`; `.treeweaver_project` remained; no implicit `.arkhe_project` was added.
- IQ-TREE: official binary 3.1.3, copied four-gene matrix and partition file, command used `-T AUTO -ntmax 8`, return code 0.
- IQ-TREE explicitly reported `BEST NUMBER OF THREADS: 1`; ARKHE recorded actual threads as 1 rather than the cap of 8.
- AUTO, maximum 12, maximum 16, and custom 24 command records were also generated and checked.

## Current MrBayes/MPI acceptance

The actual available MrBayes binary is 3.2.7a and its startup reports an empty `Features:` field. It is therefore classified `SERIAL_MRBAYES`, not MPI.

No `mpicc`, `mpirun`, or `mpiexec` is available in the current environment. The MPI pair status is `mpicc was not found`. ARKHE did not install a runtime, use `sudo`, or modify the user's environment because installing a new MPI runtime requires separate explicit confirmation.

Consequently, the live 8-process MPI smoke test was **not executed** and MPI verification remains false. This is an environmental limitation, not a reported success.

## Parallel ML/BI acceptance

IQ-TREE and MrBayes were launched concurrently in isolated output files for a TEST-only acceptance:

- IQ-TREE maximum: 8; return code 0.
- MrBayes build: serial; effective processes: 1; return code 0.
- Displayed simultaneous ceiling: 9 CPU execution units.
- Resource split: false.
- Project total limit: none.
- Cross-project limit: none.

The result demonstrates accurate serial fallback recording. It does not claim that MPI was used.

## Scientific impact

Phase 5.5 changes branding, resource command construction, tool verification, execution prefixes, and provenance fields. It does not change MAFFT/ClipKIT models, COI site decisions, partition models, MCMC science parameters, taxon handling, rooting, support matching, saturation decisions, prepared-data reuse, or input FASTA content.

# Phase 5.6 Server MPI MrBayes Validation

Validation date: 2026-07-14 CST

This phase deployed the current ARKHE checkout on the user's Linux server and
validated a user-level MPI MrBayes build. The work did not change scientific
default parameters, did not use sudo, did not modify global server environment,
and did not alter Phase 4.75, Phase 5, or Phase 5.5 historical validation
artifacts.

## 1. Server basics

- Host: `<validation-server>`
- User: `<validation-user>`
- OS/kernel: `Linux 6.8.0-101-generic x86_64`
- Architecture: `x86_64`
- Python: `3.13.13`
- Working copy: `$ARKHE_VALIDATION_ROOT`

## 2. ARKHE version

- Branch: `feature/project-workflow`
- Required base HEAD: `eb6516f0049dbcbf7a9f2818429bbf5eeacbfd40`
- `arkhe --version`: `ARKHE 0.5.5`
- Project format: `2`, legacy format `1` supported

Phase 5.6 required two minimal deployment fixes on top of the required base
HEAD:

- Preserve MPI wrapper symlink command names so OpenMPI `mpicc`/`mpirun`
  wrappers are inspected as matching tools.
- Expose the existing installer `source_url` parameter through
  `arkhe tools install-mrbayes-mpi --source-url`, so an official source tarball
  can be staged through a user-controlled local URL when the server cannot
  reach GitHub directly.

## 3. MPI discovery

Selected MPI implementation:

- MPI family: OpenMPI
- MPI version: `4.1.6`
- `mpicc`: `$HOME/system_software/miniconda3/bin/mpicc`
- `mpirun`: `$HOME/system_software/miniconda3/bin/mpirun`
- `mpiexec`: `$HOME/system_software/miniconda3/bin/mpiexec`
- `mpicc --showme:version`: `mpicc: Open MPI 4.1.6 (Language: C)`
- `mpicc --showme:command`: `x86_64-conda-linux-gnu-cc`
- compiler version: `x86_64-conda-linux-gnu-cc (conda-forge gcc 14.2.0-2) 14.2.0`
- `mpirun --version`: `mpirun (Open MPI) 4.1.6`
- `mpiexec --version`: `mpiexec (OpenRTE) 4.1.6`
- `mpicc` real target: `$HOME/system_software/miniconda3/bin/opal_wrapper`
- `mpirun` real target: `$HOME/system_software/miniconda3/bin/orterun`
- ARKHE pair check: `MPI compiler and launcher are a verified matching pair`

No sudo, module load, or global PATH modification was used. The conda MPI tools
were selected because `mpicc`, `mpirun`, and `mpiexec` came from the same
user-level Miniconda installation and reported the same OpenMPI 4.1.6 runtime.

## 4. MrBayes build and install

Existing server MrBayes before install:

- Path: `$HOME/system_software/miniconda3/bin/mb`
- Version: `3.2.7`
- Build: serial only; no MPI feature reported

Installed MPI MrBayes:

- Install prefix:
  `$HOME/.local/share/arkhe/tools/mrbayes/3.2.7a-mpi`
- Executable:
  `$HOME/.local/share/arkhe/tools/mrbayes/3.2.7a-mpi/bin/mb`
- Version: `3.2.7a`
- Build evidence: startup features include `MPI`
- Executable SHA-256:
  `5696f35594d151402dbcb55e52b74f829a1f69288ae3b26e7d231301ea13596f`

Official source:

- Upstream tag tarball:
  `https://github.com/NBISweden/MrBayes/archive/refs/tags/v3.2.7a.tar.gz`
- Server install source URL used for this run:
  `http://<local-staging-host>/v3.2.7a.tar.gz`
- Reason: the server direct GitHub download failed with `Connection refused`;
  the tarball was downloaded from the official tag on the local Mac, hash
  checked, then temporarily served to the server.
- Source archive SHA-256:
  `3eed2e3b1d9e46f265b6067a502a89732b6f430585d258b886e008e846ecc5c6`

Build commands recorded in manifest:

```text
./configure --with-mpi --without-beagle --prefix=$HOME/.local/share/arkhe/tools/mrbayes/3.2.7a-mpi
make
make install
```

Build logs:

- `$HOME/.local/share/arkhe/tools/manifests/mrbayes-3.2.7a-build/configure.stdout.log`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes-3.2.7a-build/configure.stderr.log`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes-3.2.7a-build/build.stdout.log`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes-3.2.7a-build/build.stderr.log`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes-3.2.7a-build/install.stdout.log`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes-3.2.7a-build/install.stderr.log`

Install manifest:

- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_install_manifest.json`

## 5. MPI smoke test

Smoke test command:

```text
$HOME/system_software/miniconda3/bin/mpirun -np 8 $HOME/.local/share/arkhe/tools/mrbayes/3.2.7a-mpi/bin/mb arkhe_mpi_smoke.nex
```

Scientific smoke settings:

- `nruns = 2`
- `nchains = 4`
- total chains/processes: `8`

Smoke test result:

- Status: `MPI_MRBAYES_VERIFIED`
- Return code: `0`
- MrBayes startup: `Parallel version`
- MPI process evidence: `(8 processors available)`
- NEXUS read: successful, 4 taxa and 12 characters
- Two runs and four chains: started successfully
- Output files: non-empty
- Runtime mismatch: none detected
- Hang: none

Smoke validation files:

- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_validation/mrbayes_mpi_validation.json`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_validation/mrbayes_mpi_validation.log`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_validation/arkhe_mpi_smoke.nex`

The smoke test emitted an OpenMPI CMA warning about restrictive ptrace settings.
It did not cause MPI failure; OpenMPI fell back to another shared-memory
mechanism and MrBayes returned `0`.

## 6. ARKHE tool status and doctor

`arkhe tools status` after installation:

```text
ARKHE tool status
Tool directory: $HOME/.local/share/arkhe/tools
MrBayes: MPI_MRBAYES_VERIFIED
MrBayes path: $HOME/.local/share/arkhe/tools/mrbayes/3.2.7a-mpi/bin/mb
MrBayes version: 3.2.7a
mpicc: $HOME/system_software/miniconda3/bin/mpicc
MPI launcher: $HOME/system_software/miniconda3/bin/mpirun
MPI runtime: OpenMPI 4.1.6
MPI pair: MPI compiler and launcher are a verified matching pair
MrBayes MPI verification: passed
```

`arkhe doctor` reached the existing interactive project configuration check.
It reported old Windows data paths as unavailable on Linux and `iqtree2` as not
detected under that legacy command name. The server did have IQ-TREE available
as `$HOME/system_software/miniconda3/bin/iqtree`, version `3.1.2`.

## 7. Low-cost ML/BI parallel acceptance

Acceptance root:

- `$ARKHE_VALIDATION_ROOT/phase56-parallel-acceptance-20260714-001936`

Inputs:

- Copied from `tests/fixtures/workflow_baseline_4gene/golden`
- Stored under:
  `$ARKHE_VALIDATION_ROOT/phase56-parallel-acceptance-20260714-001936/inputs`
- One fourth test taxon was added only in this independent acceptance copy
  because IQ-TREE 3.1.2 refuses bootstrap analysis with fewer than 4 sequences.
  Historical fixture and validation outputs were not modified.

IQ-TREE command:

```text
$HOME/system_software/miniconda3/bin/iqtree -s ../inputs/combined_multigene.fasta -p ../inputs/combined_multigene_partitions.nex -m MFP+MERGE -B 1000 -T 12 -pre phase56_iqtree
```

MrBayes command:

```text
$HOME/system_software/miniconda3/bin/mpirun -np 8 $HOME/.local/share/arkhe/tools/mrbayes/3.2.7a-mpi/bin/mb ../inputs/combined_multigene_for_BI_checked.nex
```

Parallel acceptance result:

- Simultaneous process PIDs: IQ-TREE `2882276`, MrBayes `2882277`
- IQ-TREE return code: `0`
- MrBayes return code: `0`
- Separate directories: yes
- Separate prefixes/logs: yes
- IQ-TREE version: `IQ-TREE version 3.1.2 for Linux x86 64-bit built May 17 2026`
- IQ-TREE requested resource ceiling: `-T 12`
- IQ-TREE log thread evidence:
  `Kernel: AVX+FMA - 12 threads (256 CPU cores detected)`
- IQ-TREE log also adjusted partition strategy for the tiny test alignment:
  `number of threads is changed to 4`
- MrBayes version: `3.2.7a`
- MrBayes MPI process evidence: `(8 processors available)`
- Resource summary: IQ-TREE max `12` + MrBayes MPI `8`; no resource split and no cross-project limiter.
- IQ-TREE tree SHA-256:
  `fe277f1ddfee9b38513c1195cc18d43fb58d9e945aef02e8a5d7f22b7b2d570f`
- MrBayes consensus tree SHA-256:
  `3b17e8d782d2f6aa4c5db6032d552a9ff0847762499bd66aa6991540a0d0f1e7`

Acceptance summary:

- `$ARKHE_VALIDATION_ROOT/phase56-parallel-acceptance-20260714-001936/parallel_acceptance_summary.json`
- `/tmp/parallel2.txt`
- `/tmp/iqtree-thread-lines.txt`

## 8. Logs and manifests

Primary server evidence files:

- `/tmp/phase56-info.txt`
- `/tmp/install.txt`
- `/tmp/parallel2.txt`
- `/tmp/iqtree-thread-lines.txt`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_install_manifest.json`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_validation/mrbayes_mpi_validation.json`
- `$HOME/.local/share/arkhe/tools/manifests/mrbayes_mpi_validation/mrbayes_mpi_validation.log`
- `$ARKHE_VALIDATION_ROOT/phase56-parallel-acceptance-20260714-001936/parallel_acceptance_summary.json`
- `$ARKHE_VALIDATION_ROOT/phase56-parallel-acceptance-20260714-001936/iqtree/phase56_iqtree.log`
- `$ARKHE_VALIDATION_ROOT/phase56-parallel-acceptance-20260714-001936/mrbayes/mrbayes.stdout.log`

## 9. Current limitations

- The server direct download from GitHub failed; this validation used the same
  official source tarball staged through a temporary local HTTP server.
- `arkhe doctor` still reports old Windows paths from `phylo_config.json`; this
  was not changed in Phase 5.6.
- `arkhe doctor` checks `iqtree2` by command name, while the server binary is
  `iqtree`.
- IQ-TREE changed effective partition threading to `4` for the tiny acceptance
  alignment, while the requested resource ceiling remained `-T 12`.
- The MPI smoke test records the OpenMPI CMA fallback warning. This is a
  performance warning, not a runtime mismatch.

## 10. Suitability for formal analysis

MPI MrBayes is suitable for ARKHE use on this server:

- User-level MPI MrBayes installed and registered.
- MPI build verified by real `mpirun -np 8`.
- ARKHE reports `MPI_MRBAYES_VERIFIED`.
- ML/BI low-cost parallel acceptance passed with real IQ-TREE and MPI MrBayes.

Formal biological analyses should still use project-specific Linux paths and
researcher-reviewed parameters. The Phase 5.6 acceptance outputs are test
outputs and are not publication results.

## 11. Merge recommendation

Recommend merging the Phase 5.6 deployment fixes into `main` after review:

- The fixes are deployment-scoped and covered by regression tests.
- Existing scientific defaults and historical validation artifacts were not
  changed.
- Local regression result: `291/291` tests passed.

Phase 6 is not required for this Phase 5.6 objective.

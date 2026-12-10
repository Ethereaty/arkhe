# Phase 5.5: MrBayes MPI policy

## Evidence and official build route

MrBayes officially supports MPI parallel execution, as described on the [MrBayes project site](https://nbisweden.github.io/MrBayes/index.html) and manual. The official 3.2.7a source `INSTALL` file documents configuring with `env MPICC=/path/to/mpicc ./configure --with-mpi`; `--prefix` installs outside system directories. Runtime invocation uses the matching MPI launcher, for example `mpirun -np 8 mb input.nex`.

ARKHE never treats a filename containing “mpi” as proof. A tool is `MPI_MRBAYES_VERIFIED` only when all of these are recorded:

- MrBayes startup/build output states MPI support;
- executable path, version, architecture, and SHA-256;
- `mpicc` and `mpirun`/`mpiexec` paths, families, versions, architectures, and compiler information;
- compiler and launcher belong to the same MPI family and installation root;
- a real 8-process smoke test exits zero, reads a small NEXUS, runs 2 runs × 4 chains, writes non-empty expected files, and has no obvious MPI error.

Open MPI and MPICH components, different versions, or different architectures cannot be mixed. A failed or absent smoke test cannot be labeled verified.

## Discovery and personal tools

Search priority is verified user-level ARKHE tools, explicitly configured MPI MrBayes, verified system MPI MrBayes, serial MrBayes, then missing. The default shared location is `~/.local/share/arkhe/tools`, configurable through `ARKHE_TOOL_HOME`.

User installation uses official source, the same MPI compiler/runtime pair, a user prefix, no `sudo`, no system-library changes, and no replacement of serial MrBayes. Download URL/hash, source version, configure command, build/install logs, installed executable hash, and validation are stored under the tool directory.

If no MPI runtime exists, installing a user-level MPI runtime is a separate advanced operation requiring explicit user confirmation. ARKHE does not silently install or load modules.

## Process count and scientific parameters

The default scientific settings are `nruns=2` and `nchains=4`, so total chains equal 8. The default MPI process count is:

`min(nruns × nchains, valid explicit MPI-process override)`

With no override, this is 8 processes. Resource selection never changes `nruns`, `nchains`, chain temperature, generations, or other MCMC settings. Increasing runs or chains is a scientific configuration change and invalidates checkpoint compatibility.

## Serial fallback

TEST may run with an explicitly recorded serial build and one effective process. EXPLORATORY or formal work never silently falls back: the user must repair/install MPI, explicitly accept serial execution, or cancel. Reports state `MPI`, `SERIAL_MRBAYES`, or `MISSING`, effective process count, launcher, and verification status.

BEAGLE, GPU, CUDA, OpenCL, cross-project scheduling, timeout, retry, and crash recovery are outside Phase 5.5.

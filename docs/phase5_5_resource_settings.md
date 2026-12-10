# Phase 5.5: IQ-TREE and combined resource policy

## Official IQ-TREE syntax

The [IQ-TREE 3 command reference](https://iqtree.github.io/doc/Command-Reference) documents `-T AUTO` for automatic thread selection and `-ntmax` as the maximum number of cores that automatic selection may allocate. The [official tutorial](https://iqtree.github.io/doc/Tutorial#utilizing-multi-core-cpus) gives the concrete form `-T AUTO -ntmax 8` and explains that IQ-TREE benchmarks the data before reporting `BEST NUMBER OF THREADS`.

ARKHE therefore uses:

| User choice | Exact resource arguments |
| --- | --- |
| Automatic | `-T AUTO` |
| At most 8 | `-T AUTO -ntmax 8` |
| At most 12 (recommended) | `-T AUTO -ntmax 12` |
| At most 16 | `-T AUTO -ntmax 16` |
| Custom N | `-T AUTO -ntmax N` |

Custom N accepts any positive integer. If N exceeds `os.cpu_count()`, ARKHE warns but does not reject it because scheduler allocations, CPU affinity, containers, and cluster environments can differ from the host report. ARKHE does not classify a machine as “local” or “server.”

## Recording requested and actual resources

The resolved workflow and run snapshot record the choice ID, label, maximum, system-reported logical cores, exact arguments, and warning. IQ-TREE logs are parsed for an explicit final thread statement such as `BEST NUMBER OF THREADS: 3`. If no supported statement exists, reports say “not explicitly reported by IQ-TREE”; they never equate AUTO, the maximum, or the host core count with actual use.

Because `workflow.resolved.json` and `run_config.json` are immutable pre-run configuration records, their `actual_threads` field begins as `null` with an explicit “pending software report” source note and is not rewritten after execution. The final observed value belongs in the post-run parameter/method reports and raw IQ-TREE log. This preserves the Phase 5 configuration/result boundary without guessing or falsifying an earlier snapshot.

Reports retain IQ-TREE version, full command, start/end times, seed, return code, stdout, stderr, and warnings. MAFFT receives no new resource menu in Phase 5.5.

## ML and BI together

IQ-TREE and MrBayes resources are independent. If IQ-TREE is capped at 12 and verified MPI MrBayes uses 8 processes, the displayed possible simultaneous total is 20 CPU execution units. ARKHE neither subdivides one setting nor creates a project/global budget.

Different projects can run concurrently using the same verified user-level tools. ARKHE creates no cross-project queue, fifth-project rule, global allocation table, or global scheduler.

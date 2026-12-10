# Error recovery policy

ARKHE keeps an opened project and run in context when an operation raises an
unexpected exception. The project dashboard is reopened directly; the user is
not sent back to the startup run-mode menu.

For a persisted full-auto workflow failure, ARKHE offers two actions:

1. retry the exact failed step; or
2. return to the currently opened project dashboard with the failure intact.

An explicit retry changes only the selected `FAILED` step back to `PENDING`.
Previously `COMPLETED` predecessors remain completed only if their registered
artifacts still pass integrity checks.
Dependency-blocked downstream steps are reopened and evaluated after the retry.
For a parallel group, a completed sibling is not rerun when only the failed
member is retried.

Before resuming a native analysis, ARKHE verifies its frozen workflow and input
materialization, and rechecks completed prerequisites even if the run was
interrupted. A changed or missing output invalidates its producer and dependent
nodes; explicit retry rebuilds those nodes from the frozen inputs. The
invalidation reason and earlier attempts are retained. Do not edit a frozen
run to request a new model or dataset: create a new AnalysisInstance instead.

In batch mode, an interrupted or paused run with changed completed inputs is
left untouched unless `--retry-failed` was supplied. The COI alignment consumer
also verifies the registered source immediately before and after tool execution;
outputs from a changing source are not accepted as valid results.

The failed attempt is retained in the step's `attempt_history`, including its
message, warnings, artifact IDs, and timestamp.

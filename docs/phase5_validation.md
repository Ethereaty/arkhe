# Phase 5 validation

## Automated regression

Phase 5 final regression was run on 2026-07-12 with Python compilation and `git diff --check`. Coverage includes startup/project scope, accession/FASTA normalization, presets, immutable workflows, saturation, dynamic pauses, isolated parallel failures, prepared-data hashes, cloning, MrBayes continuation, provenance reports, Phase 4.75 golden fixtures, exact support matching and reroot invariants.

## Real copied-project acceptance

The protected source remained `TreeWeaver_validation_4gene_VALIDATION`. Acceptance ran in the independent copy `TreeWeaver_phase5_VALIDATION_3`, with a new project identity. Machine-readable evidence is `reports/phase5_validation.json` in that copy.

- all four local FASTA files were standardized; original SHA-256 values stayed unchanged;
- two additional focal individuals remained separate taxon IDs;
- the saved annotated GenBank fixture produced five candidates;
- live NCBI accession `NC_012920.1` was fetched successfully; no network failure was hidden;
- a TreeWeaver prepared-data package was exported and hash-verified;
- ML-only IQ-TREE 3.1.3 completed with return code 0 and required outputs/log marker;
- BI-only MrBayes 3.2.7a completed with return code 0 and required outputs/log marker;
- parallel IQ-TREE/MrBayes both completed with independent directories and logs;
- saturation JSON/TSV/interpretation files were generated from acceptance values, with explicit COI12 user choice and no automatic deletion;
- EXPLORATORY and FORMAL_CANDIDATE runs used separate directories, reused only prepared data, and copied no test trees;
- all nine publication/provenance report products were generated;
- 10M and 20M MrBayes presets were command/dry-run checked only and were not executed.

The copied acceptance reused the Phase 4.75 verified 13-taxon × 3622-bp COI12 prepared matrix for low-cost inference. It also exercised fresh four-file local intake, but did not repeat the already completed Phase 4.75 heterogeneous per-record COI frame correction. That distinction is recorded rather than calling prepared-data reuse a fresh raw-to-matrix inference.

The short MrBayes acceptance demonstrates execution and parsing, not scientific convergence or publication readiness. Live retrieval was intentionally one record; feature extraction branches remain deterministic through saved GenBank fixtures.

Phase 5 does not alter Phase 4.75 golden matrices or exact tree comparison rules. New results can differ when the researcher explicitly selects another preset, COI12 instead of COI123, a different rooting reference, or corrected model preparation. TEST and non-converged BI runs are excluded from formal recommendations.

Timeouts, crash recovery, durable process supervision, automatic retry policy, distributed/MPI scheduling, GUI, packaging/installers, and richer checkpoint lifecycle management remain deferred to Phase 6.
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.

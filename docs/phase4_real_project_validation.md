# Phase 4.75: real four-gene project validation

## Decision and scope

Phase 4.75 completed on 2026-07-12 on branch
`feature/project-workflow`. A real four-gene subset was processed through
taxon audit, QC, alignment, codon-aware trimming, concatenation, IQ-TREE,
MrBayes, exact ML/BI support comparison, multi-taxon outgroup-clade rooting,
final reporting, and archive generation.

This was a validation-only run. It did not add a scientific method, GUI,
parallel execution, saturation analysis, accession downloading, ABGD, or ASAP,
and it did not enter Phase 5. The outputs are not publication results.

## 1. Validation project and protected inputs

- Project:
  `<local-validation-root>/TreeWeaver_validation_4gene_VALIDATION`
- Run: `VALIDATION_20260711_4gene`
- Dataset: a pre-existing real 13-taxon subset, not synthetic data.
- Taxa: 13 total, 11 ingroup, 2 biological outgroups, 1 focal taxon.
- Biological outgroups and rooting reference:
  `Notoplana_australis` and `Cestoplana_rubrocincta`.
- Focal taxon: `New_species_1`.

The source project was not modified. Its four input FASTA files remained
byte-identical:

| Gene | Taxa | SHA-256 |
| --- | ---: | --- |
| COI | 10 | `8e68d01ca98b94e3c13fd9481a7cfd919645e06131a14caa13c20479de54f0c2` |
| 16S | 7 | `c1e9bf2a423f286a435c09802f7ce06d2c1a459c53b429f586d73266ae61c6e0` |
| 18S | 9 | `c29abd6b6f09bfc29368b5df8881f01f175c449dbd9f643f76cef213dcb7bdcc` |
| 28S | 13 | `e8ebe8e810c7a71446fb13dbf337f04cd21592ac71b97c372de87fcf99e4d34` |

## 2. Preflight and isolated tools

Preflight passed in the real iCloud path, including tool execution, versions,
directory permissions, and configuration consistency. Missing tools were
installed only inside the validation project; no global or user environment
was modified.

| Tool | Version | Validation result |
| --- | --- | --- |
| Python | 3.9.6 application runtime; 3.12.13 ClipKIT venv | pass |
| Biopython | 1.85 application runtime | pass |
| MAFFT | 7.525 | pass |
| ClipKIT | 2.12.1 | pass |
| IQ-TREE | 3.1.3 ARM64 | pass |
| MrBayes | 3.2.7a ARM64 CPU build | pass |

The project-local installation sources, build flags, executable hashes, and
archive hashes are recorded in `tools/install_manifest.json`.

## 3. Project opening and path isolation

Opening and resuming the project from a different working directory did not
create an empty run. Analysis outputs stayed within the selected run directory.
The project configuration and immutable `run_config.json` remained separate,
and low-cost validation overrides did not mutate project defaults.

## 4. Taxon metadata audit

The project-level `taxa.tsv` audit passed with zero errors and zero warnings.
FASTA/tree identifiers use stable `taxon_id` values. The audit generated the
taxon-gene matrix plus ingroup, outgroup, focal, unassigned, and validation
reports. Both biological outgroups had usable sequence data. Multiple
outgroups were not joined into an invalid MrBayes `outgroup` command.

## 5. Alignment, ClipKIT, and COI codons

The raw COI sequences did not share one source-frame offset. A provenance
script selected the unique stop-free frame under genetic code 9 for each taxon,
translated the sequences, aligned proteins with MAFFT, and back-translated
whole codons. The resulting 10-taxon codon alignment was 1080 bp and passed
TreeWeaver's translation, complete-codon, internal-stop, and partial-gap checks.

Real ClipKIT 2.12.1 results:

| Gene | Input bp | Trimmed bp | Taxa | Mode |
| --- | ---: | ---: | ---: | --- |
| COI | 1080 | 717 | 10 | `kpic-gappy --codon --log` |
| 16S | 464 | 421 | 7 | `kpic-gappy` |
| 18S | 1720 | 1662 | 9 | `kpic-gappy` |
| 28S | 1234 | 1061 | 13 | `kpic-gappy` |

COI123, COI12, and COI3 lengths were 717, 478, and 239 bp. The complete
ClipKIT site log and source-column mapping were retained. COI12 was generated
only after codon phase was guaranteed; TreeWeaver did not automatically decide
that the third position should be excluded.

The incremental ClipKIT summary now contains all four genes. Partial runs no
longer report overall success, and a later single-gene completion merges into
the existing summary instead of deleting other gene rows.

## 6. Concatenation

Allow-missing concatenation produced 13 taxa and 3622 columns:

- COI12: 1-478;
- 16S: 479-899;
- 18S: 900-2561;
- 28S: 2562-3622.

The matrix, partition files, gene coverage, taxon missingness, and missing-data
tables were written under `06_concat` and recorded in the manifest.

## 7. Real IQ-TREE execution

The final validation command used IQ-TREE 3.1.3 with seed 47511,
`MFP+MERGE`, four input partitions, 1000 ultrafast bootstrap replicates, and
one thread. It exited with code 0 and emitted all required non-empty outputs
plus a normal-completion log. ModelFinder merged the four starting partitions
to three. IQ-TREE warned that four sequences contained more than 50% missing or
ambiguous data; this is retained as a data warning rather than a process
failure.

The first attempted quick command using `-B 100` was preserved as failed
provenance. The code now enforces IQ-TREE's legal minimum of 1000 for `-B`.

## 8. Real MrBayes execution and convergence

MrBayes 3.2.7a read the 13-taxon, 3622-character matrix and applied all four
configured models:

- COI12: `nst=6 rates=invgamma`;
- 16S: `nst=6 rates=gamma`;
- 18S: `nst=6 rates=gamma`;
- 28S: `nst=6 rates=invgamma`.

The generated block preserved `prset`, `unlink`, `ratepr`, partition, and MCMC
settings. No invalid multi-name outgroup command was emitted. The validation
run used `ngen=2000`, `samplefreq=100`, `nchains=4`, and `nruns=2`, and exited
with code 0.

Program completion was correctly separated from convergence:

- ASDSF: 0.111648;
- average PSRF: 1.090;
- maximum PSRF: 2.298;
- ESS: unavailable in this short run;
- convergence state: `not_converged`.

Therefore the BI result proves execution and parsing only. It is not reliable
for scientific interpretation.

## 9. ML/BI comparison and multi-outgroup rooting

ML and BI had identical 13-taxon namespaces but different topologies.
TreeWeaver preserved independent ML and BI trees and emitted a separate
shared-clades tree. Of 10 ML internal branches, 6 had one unique exact BI split
match; 4 unmatched branches were marked `NA`. No posterior probability was
guessed or reused.

The two-taxon rooting reference was monophyletic in the ML, BI, and
shared-clades trees. File-level round-trip verification gave:

| Tree | Taxa unchanged | Unrooted splits unchanged | Maximum patristic delta |
| --- | --- | --- | ---: |
| ML | yes, 13 | yes | `2.7755575615628914e-17` |
| BI | yes, 13 | yes | `1.3877787807814457e-17` |
| shared clades | yes, 13 | yes | `2.7755575615628914e-17` |

All are below the `1e-9` tolerance. Tree serialization now retains 15
significant digits; the previous Biopython five-decimal default was rejected
because it changed file-level patristic distances by about `1.7e-5`.

## 10. Provenance and artifact recovery

`manifest.json`, `status.json`, the artifact registry, workflow plan, external
runner logs, commands, tool versions, seeds, timestamps, return codes, and
output hashes were produced. Failed attempts remain failed even after a later
successful retry.

Artifact discovery now assigns precise ownership to COI123/COI12/COI3 and ML,
BI, and shared rooted trees. A stale artifact can return to valid only after a
recorded successful rerun whose timestamp is later than the stale transition
and whose manifest hash matches; file existence alone is insufficient.

## 11. Final report and archive

Workflow planning ended with `recommended_next_step = null`. All required
steps are complete; warning states reflect legacy adoption, topology conflict,
unmatched branches, and non-converged MCMC rather than process failure.

`09_final_tree/final_keep` contains 26 current files, including the exact final
IQ-TREE prefix, exact final MrBayes prefix, independent ML/BI trees, shared
clades, all three rooted trees, matching table, logs, method summaries, matrix,
and partitions. The absent combined-support tree is expected because ML and BI
topologies differ.

## 12. Bugs fixed during the completed acceptance

The real run exposed and fixed localized correctness blockers, including:

- current ClipKIT log-name compatibility;
- legal IQ-TREE quick-bootstrap count;
- annotated MrBayes consensus-tree parsing;
- safe monophyletic multi-taxon clade rooting;
- failed-retry provenance preservation;
- precise codon/rooted artifact ownership and source lineage;
- migration of corrected discovery records;
- partial ClipKIT success and incremental summary loss;
- recovery after a genuine identical-output rerun without weakening
  provenance checks;
- high-precision Newick branch-length serialization;
- selection and archiving of the newest successful MrBayes prefix and all
  independent/rooted final trees.

No large refactor was performed.

## 13. Tests

The final complete suite result was:

```text
Ran 155 tests in 3.021s
OK
```

New regression coverage includes partial ClipKIT completion, incremental
summary merge, corrected artifact migration, identical-output rerun recovery,
refusal to clear stale state from an old success record, precise tree-file
round trips, newest MrBayes-prefix selection, annotated consensus parsing,
multi-taxon rooting, and exact/ambiguous support matching.

## 14. Result-change assessment

The fixes can change old outputs only where old behavior was incorrect:
illegal IQ-TREE bootstrap commands, partial ClipKIT success state, truncated
tree branch lengths, guessed or duplicated support mappings, wrong MrBayes
prefix selection, or invalid multi-outgroup handling. Sequence trimming,
concatenation, and inference settings used in the final validation are recorded
explicitly. Original source FASTA files and prior uniquely prefixed external
tool results were retained.

## 15. Recommendation

Phase 4.75 passes as a real-tool end-to-end software acceptance. TreeWeaver may
proceed to Phase 5 after user confirmation; no Phase 5 work was performed here.

This does not make the short validation analysis publishable. Any biological
use requires a formal MrBayes run that reaches acceptable ASDSF, PSRF, and ESS,
plus review of the four high-missingness sequences and the ML/BI topology
conflict.

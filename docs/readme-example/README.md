# How to check the README figures

The figures use the [five-taxon public example](../../examples/public_4gene/README.md). They are illustrations made from ARKHE 0.7.1 outputs. ARKHE 0.7.1 itself writes the alignments, Newick trees and run reports. This check uses publicly archived sequences and makes no species-delimitation claim.

## Trace the highlighted tip

The [accession table](../../examples/public_4gene/frozen_inputs/accessions.tsv) assigns four records to `Amemiyaia_pacifica`. Look for `/isolate="YO20170823_01"` in the source feature of each record.

| Marker | Annotated ENA record | Bases supplied to the workflow |
| --- | --- | ---: |
| COI | [LC508203.1](../../examples/public_4gene/frozen_inputs/source_records/LC508203.1.embl) | 711 |
| 16S | [LC508185.1](../../examples/public_4gene/frozen_inputs/source_records/LC508185.1.embl) | 473 |
| 18S | [LC508166.1](../../examples/public_4gene/frozen_inputs/source_records/LC508166.1.embl) | 1,736 |
| 28S | [LC508143.1](../../examples/public_4gene/frozen_inputs/source_records/LC508143.1.embl) | 1,014 |

The COI record has 712 bases. Its CDS annotation specifies `codon_start=2` and translation table 9. The [input builder](../../examples/public_4gene/frozen_inputs/build_public_demo.py) starts at base 2, leaving 711 bases before alignment. See the [record-level lengths](../../examples/public_4gene/frozen_inputs/record_qc.tsv).

The first illustration uses the tree from the ClipKIT 2.7.0 run. The letters come from columns 223–237 of the **trimmed COI alignment** in both runs, counted from 1. These are alignment coordinates, independent of the coordinates in the original records. The [tip table](tips.tsv) lists all displayed letters and accession versions.

## Compare the two runs

Both checks ran on macOS ARM64 with Python 3.12, Biopython 1.85, MAFFT 7.526 and the same single-core build of IQ-TREE 3.1.2. Each used partitioned GTR+G, seed 24680, 1,000 ultrafast bootstrap replicates and the example's declared outgroup, *Cestoplana rubrocincta*. The trees show topology only. Internal numbers are ultrafast bootstrap percentages, preserved on the corresponding unrooted splits during rerooting.

| ClipKIT | 16S | 18S | 28S | COI | Total sites | Rooted Newick |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 2.7.0 | 319 | 1,705 | 1,075 | 417 | 3,516 | [Tree A](clipkit-2.7.0.nwk) |
| 2.17.0 | 319 | 1,705 | 1,076 | 417 | 3,517 | [Tree B](clipkit-2.17.0.nwk) |

The 28S alignments were identical before trimming. With the default ambiguity handling of each version in `kpic-gappy` mode, column 306 was excluded in A and retained in B. In B this became column 282 of trimmed 28S and column 2,306 of the concatenated matrix. Removing it makes all five sequence strings identical to A. The original files are preserved.

The shared split groups *Amemiyaia* and *Discocelis*. In A the other internal split separates *Echinoplana* and *Ceratoplana* from the remaining three taxa. In B it separates *Ceratoplana* and *Cestoplana* from the other three. These statements describe unrooted splits. The weak support and single seed limit interpretation. This comparison cannot establish that one site determines the true relationship.

The [run table](runs.tsv) contains matrix, partition and tree hashes. Compare the workflow with the direct IQ-TREE call **within each row**. Both comparisons gave matching unrooted tree files and a reported absolute log-likelihood difference of zero. Likelihoods across different alignments are not directly comparable.

## Reproduce the check

Install the tools separately. From the source root, select the two ClipKIT executables in their own environments. Keep MAFFT and IQ-TREE unchanged. Substitute the actual executable paths on your machine.

```bash
python examples/public_4gene/run_validation.py --output-root ../check-a --clipkit /path/to/2.7.0/bin/clipkit
python examples/public_4gene/run_validation.py --output-root ../check-b --clipkit /path/to/2.17.0/bin/clipkit
```

Read `latest_run.json` under each output root, then inspect `validation_summary.json` and `iqtree_comparison.json` in the indicated attempt. Within that attempt, open `project/runs/public-four-marker-ml/` and inspect these files.

- `02_mafft/28S_mafft.fasta` and `03_clipkit/28S_trimmed.fasta`
- `03_clipkit/COI_trimmed.fasta` and `06_concat/combined_multigene.fasta`
- `09_final_tree/ML_rooted.treefile` and `reports/software_versions.tsv`

The historical [reference example](../public_case_study.md) documents a different ARKHE build. All values on the current landing page are from the paired 0.7.1 runs described here.

[Back to ARKHE](../../README.md) · [Chinese guide](../../README.zh-CN.md)

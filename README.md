<p align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/assets/ARKHE-dark.svg"><img src="docs/assets/ARKHE-light.svg" alt="A smiling marine flatworm with a branching stripe" width="116"></picture></p>

# ARKHE

**Multigene trees and COI barcodes for taxonomists**

Developed by **Qi Zhong** at Shenzhen University.

Which four sequences went into the tip labelled *Amemiyaia pacifica*?

I started [TreeWeaver](https://github.com/Ethereaty/arkhe/tree/66b22ffacaec662f47d80502ccd8e7cd106a7db0) in June 2026 to automate multigene tree building for my marine flatworm research. I released its successor, ARKHE, publicly in December 2026. ARKHE records the specimens, sequences, settings, software versions and warnings behind each tree.

[Run the example](#run-the-example) · [Your data](#work-with-your-own-data) · [Reference](docs/reference.md) · [Chinese guide](README.zh-CN.md) · [Releases](https://github.com/Ethereaty/arkhe/releases)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/records-en-dark.svg">
  <img src="docs/assets/records-en-light.svg" width="960" alt="Five polyclad taxa and 15 aligned COI columns. The highlighted Amemiyaia pacifica tip links to four accession versions for isolate YO20170823_01.">
</picture>

*The highlighted tip represents isolate `YO20170823_01`.* All four [source records](docs/readme-example/README.md#trace-the-highlighted-tip) name that isolate. The tree uses all four genes. The letters show 15 columns of the trimmed COI alignment. Both figures show topology and bootstrap support, with branch lengths omitted.

## What changed between two runs?

We ran the same 20 public records through ARKHE 0.7.1 twice. We changed the ClipKIT version and kept the alignment program, tree search settings and random seed fixed. One column of 28S differed between the resulting matrices.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/contrast-en-dark.svg">
  <img src="docs/assets/contrast-en-light.svg" width="960" alt="ClipKIT 2.7.0 yielded 3,516 sites and 2.17.0 yielded 3,517. One internal split differed. The ambiguous K at aligned site 306 belongs to Echinoplana celerrima.">
</picture>

*The middle column shows the five bases before trimming.* K means G or T. ClipKIT 2.7.0 dropped this column and 2.17.0 kept it. The numbers on the branches are ultrafast bootstrap percentages from IQ-TREE.

The orange branches show two weakly supported placements of *Echinoplana*. In each run, calling IQ-TREE directly on that run’s matrix reproduced the same tree and likelihood as the workflow.

[Inspect both trees, the site counts and the exact settings](docs/readme-example/README.md)

## Run the example

ARKHE supports Python 3.9 or newer on macOS and Linux. The example below uses Python 3.12 and pins Biopython 1.85 because the offline check compares the version string in the original manifest. From the root of a fresh [source checkout](https://github.com/Ethereaty/arkhe/releases/tag/v0.7.1), run

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install . "biopython==1.85"
arkhe --version
```

**Check the records offline.** This rebuilds the inputs from the bundled ENA records and compares them with the saved files. Choose an output directory that does not yet exist.

```bash
python examples/public_4gene/frozen_inputs/verify_offline.py --output ../arkhe-records
```

**Build the tree.** Install MAFFT, ClipKIT and IQ-TREE separately and put them on your PATH. This example needs no MrBayes installation.

```bash
python examples/public_4gene/run_validation.py --output-root ../arkhe-demo
```

Open `../arkhe-demo/latest_run.json` to find the latest attempt. In that directory, start with `validation_summary.json` and `iqtree_comparison.json`. The [example guide](examples/public_4gene/README.md) explains how to use specific executables.

Both illustrated runs passed the direct comparison and finished with `COMPLETED_WITH_WARNINGS`. The 18S records included length outliers, and two 28S records contained ambiguous bases. Those warnings stay in the report.

## Work with your own data

Run `arkhe analysis new` for guided setup. Use `arkhe analysis new --help` for batch options. Each analysis gets its own record of which sequences were included or excluded. You can use one set of specimens for a multigene tree and another for a COI analysis in the same project.

| Question | What to check |
| --- | --- |
| Which specimens belong in my tree? | Match stable taxon IDs across markers. Choose the outgroup and check coverage before interpreting the tree. |
| How did I infer the tree? | Review the MAFFT alignment, ClipKIT trimming and IQ-TREE model. For Bayesian inference, examine the MrBayes traces and convergence diagnostics. |
| How do my COI sequences differ? | Confirm the genetic code before translation. Inspect p-distances or K2P distances. Treat experimental ASAP and bPTP groupings as hypotheses. |

The default presets are for testing. After choosing your study settings and creating the analysis, run `arkhe analysis resume ANALYSIS_ID --project-root PROJECT` with the ID and directory from setup. The [fruit fly](examples/arthropoda/README.md) and [primate](examples/vertebrata/README.md) examples illustrate why the COI translation table matters.

[Tool setup](docs/reference.md) · [Linux and WSL2](docs/linux_wsl.md) · [Validation limits](docs/validation_scope.md) · [CI](https://github.com/Ethereaty/arkhe/actions/workflows/ci.yml)

## Cite and contribute

Cite the [ARKHE version](CITATION.cff) you used and each external program that contributed to your analysis. If a result surprises you, [open an issue](https://github.com/Ethereaty/arkhe/issues) with the tool versions and a minimal example you can share publicly.

[Contributing](CONTRIBUTING.md) · [Changes](CHANGELOG.md) · [MIT license](LICENSE)

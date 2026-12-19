# ARKHE

*Multigene trees and COI barcodes for taxonomists, without losing track of what went into them.*

[![CI](https://github.com/Ethereaty/arkhe/actions/workflows/ci.yml/badge.svg)](https://github.com/Ethereaty/arkhe/actions/workflows/ci.yml)
· [Simplified Chinese](README.zh-CN.md) · [Full reference](docs/reference.md)

## Why I built this

I started ARKHE while building phylogenies of polyclad flatworms. The trees
themselves were not the hard part. The hard part was everything around them:

- sequences pulled from GenBank sitting next to our own, with taxon names that
  did not quite match across genes;
- a COI tree and a four-gene tree that were supposed to use different sets of
  specimens, and a few weeks later nobody remembered which ones;
- rerunning the whole pipeline because one alignment changed, and not being
  sure which results were now out of date;
- translating COI with the wrong genetic code and only noticing when the
  protein alignment looked strange.

ARKHE is my attempt to make that bookkeeping automatic. You tell it what
question you are asking (a multigene phylogeny, or a COI barcode analysis),
pick the sequences, and it runs the usual tools (MAFFT, ClipKIT, IQ-TREE,
MrBayes, and optionally ASAP and bPTP) while recording exactly what it did.

## What it does for you

- **Every analysis is frozen.** The sequences you included and excluded (and
  why), the parameters and the input hashes are saved with each analysis. Six
  months later you can still say exactly how a tree was made.
- **Different questions, different datasets.** One project can hold a
  four-gene tree on 57 taxa and a COI-only barcode analysis on a different set
  of specimens, without one overwriting the other.
- **It asks instead of guessing.** COI is translated with the genetic code
  annotated in the GenBank records, or the one you specify. If neither is
  available, ARKHE stops and asks. It will not pick an outgroup for you, and
  it will not quietly merge two records it thinks are the same organism.
- **Only stale steps are rerun.** If an input changes, the steps that depend
  on it are marked out of date and rerun. Completed results that are still
  valid are kept.
- **Honest reports.** Each run produces Markdown, HTML, JSON and TSV reports
  with the actual commands and versions. Program success, data QC and MCMC
  convergence are reported separately, because "it finished" is not the same
  as "it is right".
- **Works on a laptop or a server.** You can use the interactive wizard, or run
  the same analysis non-interactively in a batch job.

## Quick start

You need Python 3.9 or newer and Biopython. Install whichever external tools
your analysis uses (MAFFT, ClipKIT, IQ-TREE and MrBayes for a multigene tree).
ARKHE does not bundle them.

```bash
git clone https://github.com/Ethereaty/arkhe.git
cd arkhe
python3 -m pip install .

arkhe preflight        # check which tools ARKHE can find
arkhe analysis new     # start the wizard
```

The wizard asks what you want to find out, then helps you create a project
from NCBI accession numbers or your own FASTA files, choose sequences and set
up the analysis. Nothing runs until you say so:

```bash
arkhe analysis resume ANALYSIS_ID
```

Scripting the same thing:

```bash
arkhe analysis new --type multilocus_phylogeny --create-project \
  --project-root my_project \
  --input COI=COI.fasta --input 16S=16S.fasta \
  --input 18S=18S.fasta --input 28S=28S.fasta \
  --genetic-code 9 --outgroup Some_outgroup_taxon
```

The default IQ-TREE and MrBayes settings are **quick test settings**, chosen
so you can check that the pipeline runs. For results you intend to publish,
choose a preset (`--iqtree-preset`, `--mrbayes-preset`) or pass your own
settings with `--parameters`.

## Try it on public data

`examples/public_4gene/` contains five polyclad taxa with COI, 16S, 18S and
28S from public GenBank/ENA records, with the original records frozen so the
example does not depend on downloads. See its
[README](examples/public_4gene/README.md) for the commands.

The [fruit fly](examples/arthropoda/README.md) and
[primate](examples/vertebrata/README.md) examples use COI alone. They check
automatic selection of mitochondrial translation tables 5 and 2, respectively,
and show how ARKHE handles conflicting annotations.

## What to keep in mind for ARKHE 0.7.1

- The multigene workflow is the main, tested path. ASAP and bPTP integration
  is still experimental.
- macOS and Linux are supported. WSL2 should work but has not been formally
  validated. Native Windows is not supported.
- The test suite runs on every push, but CI does not install MAFFT, IQ-TREE
  or the other external programs. Real tool runs are checked separately; see
  [validation scope](docs/validation_scope.md).
- ARKHE keeps a careful record. It does not replace your judgement: check
  reading frames, convergence diagnostics, rooting and taxon coverage
  yourself.

## Learn more

- [Full reference](docs/reference.md): every command, input format, project
  layout, configuration, tool discovery and the safety model.
- [Linux, servers and WSL2](docs/linux_wsl.md)
- [Validation scope and limitations](docs/validation_scope.md)

## Feedback, citing and license

If you try ARKHE on your own group of organisms, I would love to hear how it
went, especially when something is confusing or breaks. Please open an
[issue](https://github.com/Ethereaty/arkhe/issues).

If ARKHE helps your work, please cite the exact version you used (see
[`CITATION.cff`](CITATION.cff)). Please also cite the underlying programs
(MAFFT, ClipKIT, IQ-TREE, MrBayes, ASAP, bPTP), since they do the real
computation.

Released under the [MIT License](LICENSE) by Qi Zhong.

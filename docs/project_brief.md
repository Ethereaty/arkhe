# ARKHE: making phylogenetic analyses inspectable

## Research problem

A final tree does not identify all decisions that produced it. Taxon selection,
sequence versions, coding frames, model settings and interrupted executions can
be difficult to reconstruct from a collection of scripts and output folders.
Different questions within one taxonomy project may also require different
marker and specimen sets.

ARKHE addresses this workflow problem by separating a project's research-data
repository from the dataset and settings used by each analysis. It is designed
for multilocus phylogenetics and exploratory COI analysis. It does not introduce
a new phylogenetic-inference algorithm.

## Design choices

Each analysis freezes a DatasetSnapshot, its effective parameters and its
workflow dependencies. The workflow records tool invocations, output hashes,
upstream artifacts and execution state. Coding COI follows translation,
protein alignment and codon back-translation; ribosomal markers follow a
nucleotide-alignment route. Quality-control failures are reported rather than
resolved by silently removing sequences.

This separation matters when a COI exploration and a four-marker phylogeny
share a project but do not share exactly the same input set. It also makes a
changed intermediate file an integrity event rather than an undocumented new
analysis. Established tools perform alignment, trimming and inference; ARKHE
provides the data contracts, orchestration, checks and provenance around them.

## Demonstration evidence

The bundled [public dataset](../examples/public_4gene/frozen_inputs/DATA_PROVENANCE.md)
contains 20 exact accession versions: five polyclad taxa across COI, 16S, 18S
and 28S. Cross-marker assignments are supported by consistent voucher or
isolate annotations. Raw database records and extraction coordinates are
retained. COI inputs use annotated translation table 9 and omit only annotated
incomplete terminal codons; ambiguous rRNA bases remain visible.

The [public case study](public_case_study.md) records two fresh-project runs
with identical matrices and trees, direct-tool agreement, and preserved
rerooting support. The development verification includes regression tests for parameter
propagation, frozen-input consistency and interrupted-run recovery. These tests
are evidence about software contracts, not proof that a particular phylogeny is
biologically correct. A real-tool example and a direct-call comparison test a
narrow execution path; they cannot establish general accuracy or novelty.

## Scientific and engineering boundaries

The five-taxon case is a reproducibility demonstration, not a new-species study
or a sampling-complete phylogeny. Single-locus partitions are hypotheses, not
taxonomic conclusions. Bayesian convergence, broader sampling, alignment
review, sensitivity analyses and biological interpretation remain necessary
where the scientific question calls for them.

Version 0.7.0.dev1 is a development build. Optional delimitation providers,
concurrent repository writes and clean-machine reproduction by an external
user remain explicit follow-up work; see [validation scope](validation_scope.md).
The immediate aim is a small, inspectable research workflow with defensible
evidence, rather than a claim of universal coverage.

## Research relevance

ARKHE illustrates a research practice: turn methodological assumptions into
visible, testable constraints; preserve failed attempts; and separate technical
success from biological support. Its value is strongest when demonstrated
alongside a concrete research question and an honest account of the author's
own decisions, implementation contributions and validation work.

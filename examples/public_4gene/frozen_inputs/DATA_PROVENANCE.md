# Frozen public four-gene demonstration dataset

This dataset provides **20 public INSDC nucleotide records, representing five
taxa and four markers**, for Arkhe technical integration and reproducibility
checks. It reproduces the exact accession table already present in
`examples/public_4gene/accessions.tsv`. No accession or taxon was substituted.
It contains no unpublished sequences from the developer's research project.

The records support a small real-input software demonstration. This is not a
species-delimitation study, a sampling-complete phylogeny, or a claim that any
short demonstration run is suitable for publication. `taxonomic_conclusion`
is explicitly `false` in the manifest.

## Contents

- `accessions.tsv`: original 20 accession.version identifiers and stable taxon IDs.
- `source_records/*.embl`: exact individual annotated ENA record blocks, with
  their original content and record terminators retained.
- `source_records/source_catalog.json`: public retrieval URLs, original source
  container hashes, per-record hashes, and retrieval history.
- `raw_features/*.fasta`: complete annotated CDS/rRNA feature extractions, before
  frame normalization; the COI translation FASTA contains complete-codon translations.
- `inputs/*.fasta`: unaligned analysis inputs using stable taxon IDs.
- `manifest.json`: full record, annotation, extraction, specimen identity and QA
  metadata, together with input hashes.
- `record_qc.tsv`: compact 20-record length and coordinate table.
- `build_public_demo.py`: deterministic, offline regeneration from frozen records.
- `verify_offline.py`: checksum and relocated, network-disabled rebuild verification.
- `SHA256SUMS`: file checksums for this evidence package.

## Source and retrieval history

All records come from the [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home),
an INSDC archive. Every selected record ID, including its sequence version,
matches the accession requested by the original example table.

Sixteen records were extracted from public ENA batch responses in the local
audit cache labelled **2026-07-28**. The precise historical retrieval timestamp
was not recorded and is therefore stored as `null`, not reconstructed from the
folder date. The original source container SHA-256 and exact selected record
SHA-256 are recorded in `source_catalog.json`.

Four missing records were retrieved directly from ENA on **2026-09-05**:
[LC508206.1](https://www.ebi.ac.uk/ena/browser/view/LC508206.1),
[LC508189.1](https://www.ebi.ac.uk/ena/browser/view/LC508189.1),
[LC508170.1](https://www.ebi.ac.uk/ena/browser/view/LC508170.1), and
[LC508146.1](https://www.ebi.ac.uk/ena/browser/view/LC508146.1).
The original four-record response is retained as
`source_records/discocelis_download.embl`.

The frozen records preserve organism names and original publication references.
In particular, `Ceratoplana sp. n. JR-2020` and `Discocelis sp. YO-2019` are public
record names; they are not unpublished discoveries made in this project. No
modern taxonomic synonym or accepted species name has been substituted.

## Cross-gene specimen mapping

The four records assigned to each stable taxon ID have the same annotated
`specimen_voucher` or `isolate`. This is stronger than joining records only by a
species-name string, while remaining a check of database annotations rather
than an independent re-examination of vouchers.

| Stable taxon ID | Public source name | Shared annotation across all four genes |
|---|---|---|
| `Amemiyaia_pacifica` | Amemiyaia pacifica | isolate `YO20170823_01` |
| `Discocelis_sp_YO_2019` | Discocelis sp. YO-2019 | specimen voucher `ICHUM:6009` |
| `Echinoplana_celerrima` | Echinoplana celerrima | specimen voucher `AM W.50263` |
| `Ceratoplana_sp_n_JR_2020` | Ceratoplana sp. n. JR-2020 | specimen voucher `NMV F248135` |
| `Cestoplana_rubrocincta` | Cestoplana rubrocincta | specimen voucher `AM W.51328` |

`Cestoplana_rubrocincta` is the explicitly declared outgroup inherited from the
example design. The dataset builder does not infer an outgroup from a tree.

## Gene annotations and extraction policy

One annotated feature is extracted per accession, respecting its coordinates
and strand. All 20 selected features are forward-strand, partial sequences;
their fuzzy original location strings are retained in `manifest.json` alongside
explicit 1-based inclusive extraction coordinates.

The COI records explicitly annotate COX1 / cytochrome c oxidase subunit I/1.
The six LC-series ribosomal records explicitly annotate 16S, 18S or 28S.
The nine MW-series ribosomal records use generic small/large-subunit names.
For those exact accession versions, the original demo table's marker mapping
is retained and checked against the annotated subunit and organelle context:

| Exact accession versions | Declared marker | Verified annotation context |
|---|---|---|
| MW376585.1, MW376596.1, MW376599.1 | 16S | large-subunit rRNA; source organelle `mitochondrion` |
| MW376740.1, MW376751.1, MW376754.1 | 18S | small-subunit rRNA; Polycladida; no organelle qualifier |
| MW377493.1, MW377504.1, MW377507.1 | 28S | large-subunit rRNA; Polycladida; no organelle qualifier |

This is an explicit accession-specific mapping in the builder and manifest.
It is not a general rule for automatically assigning arbitrary new records.

The rRNA sequences are retained without trimming or nucleotide replacement.
LC508143.1 and MW377507.1 each contain one `K` ambiguity symbol in 28S; both
symbols are retained unchanged and recorded in the manifest. There are no other
ambiguous bases in the selected 20 sequences.

## COI frame validation

All five CDS annotations explicitly specify **translation table 9**. Raw CDS
feature sequences do not all begin at a complete codon. `inputs/COI.fasta`
therefore applies each annotation's `codon_start`, and removes only incomplete
terminal codon bases. The resulting sequences are ready for **reading frame 1,
genetic code 9**. No padding, internal editing, shared-length clipping or
sequence selection by a desired analytical result is performed.

| Accession | Raw CDS length | Annotated codon_start | Left bases omitted | Right bases omitted | Analysis length |
|---|---:|---:|---:|---:|---:|
| LC508203.1 | 712 | 2 | 1 | 0 | 711 |
| LC508206.1 | 712 | 2 | 1 | 0 | 711 |
| MW375911.1 | 807 | 2 | 1 | 2 | 804 |
| MW375897.1 | 849 | 3 | 2 | 1 | 846 |
| MW375908.1 | 784 | 2 | 1 | 0 | 783 |

All five complete-codon translations match the corresponding complete-codon
prefix of the archive's annotated protein, with **zero stop codons and zero
unknown amino acids**. Four match the entire annotated translation exactly.

MW375911.1 is the documented exception to full-length amino-acid equality:
after applying codon_start, its final two nucleotides are `GG`. The archive
translation includes a terminal glycine, which is consistent with every possible
completion `GGN` under table 9. Its 804-base analysis input translates to 268
amino acids, exactly matching the annotated first 268 amino acids; the inferred
269th terminal amino acid is not used. The full original 807-base CDS remains
available in `raw_features/COI.fasta`. This terminal partial-codon treatment is
explicitly recorded rather than silently reported as an exact full translation
match.

## Offline reproduction and verification

Python with Biopython is required. The initial build used Biopython 1.85; the
manifest records the actual builder version and script hash.

From this directory:

```bash
shasum -a 256 -c SHA256SUMS
python3 build_public_demo.py --output /tmp/arkhe-public-rebuilt
python3 verify_offline.py --output /tmp/arkhe-public-portability-check
```

The second command rebuilds from the frozen individual records without network
access or the historical research workspace. The regenerated `inputs`,
`raw_features`, `manifest.json`, `record_qc.tsv` and `accessions.tsv` should match
the supplied bytes when using the same builder and Biopython version.

The third command requires a new output directory. It copies only public source
records, the accession table and the builder into a new path containing spaces,
then reconstructs all 12 derived files in a Python child process that ignores
`PYTHONPATH` and excludes the current directory from module lookup. The installed
Python and Biopython runtime are still required, including user-site packages
if that is where the dependency is installed.
Python audit hooks reject socket operations, nested subprocesses and reads of
this original package during that rebuild. It writes the byte-level comparison
to `portability_results.json`. This checks relocation on the current machine;
it is not independent-user, cross-platform or tree-inference validation.

Do not call the five-taxon example evidence of species delimitation accuracy,
the validity of a proposed new species, or general correctness on all taxa.
It tests a specific source-to-analysis path with public data, recorded
assumptions and inspectable provenance.

# ntSynt Multi-Genome Synteny Pipeline

A Snakemake pipeline for end-to-end multi-genome synteny analysis using
[ntSynt](https://github.com/bcgsc/ntSynt). The pipeline downloads NCBI assemblies or uses local genome FASTAs, measures pairwise divergence, detects synteny blocks, and produces summary statistics and ntSynt-viz visualisations.

---

## Table of contents

1. [Dependencies](#dependencies)
2. [Inputs and usage](#inputs-and-usage)
3. [Outputs](#outputs)

---

## Dependencies

* ntSynt
* ntSynt-viz
* Snakemake
* [NCBI datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/) - `--accessions` only
* samtools
* bedtools
* mash
* abyss
* miller
* seqtk
* weasyprint
* mafft - optional (needed when using mitochondrial sequences with `--make-tree`)
* iqtree - optional (needed when using mitochondrial sequences with `--make-tree`)
* pigz

---

## Inputs and usage

This ntSynt pipeline can be run in two modes:
- [`--accessions`](#mode-1-download-ncbi-assemblies-with---accessions): downloads + analyzes NCBI genomes using accessions
- [`--genomes`](#mode-2-use-local-assembly-fastas-with---genomes): analyzes genomes in FASTA format

### Mode 1: Download NCBI assemblies with `--accessions`

Supply a text file to `--accessions` with one versioned NCBI assembly accession per line.

`--accessions accessions.txt`

```text
GCA_009914755.4
GCA_029289425.3
GCA_028858775.3
```

Example of input name conversions TSV:
`--name-conversions accession_names.tsv`

```text
GCA_009914755.4	Human
GCA_029289425.3 Bonobo
GCA_028858775.3 Chimpanzee
```

Example command:
```bash
ntsynt_pipeline.py --accessions accessions.txt \
    --name-conversions accession_names.tsv --prefix primates
```

Assembly filtering:
- The pipeline downloads the assemblies and retains sequences that NCBI
classifies as assembled chromosomes or linkage groups 
  - It skips assemblies without any sequences that fit this criteria
- It also skips an assembly if a named chromosome appears only as unlocalized scaffolds
  - Use `--keep-incomplete` to retain the sequences from an assembly flagged by that check.

### Mode 2: Use local assembly FASTAs with `--genomes`

Supply a text file with one FASTA path per line. Plain and gzip-compressed
FASTAs are supported.

In the name-conversion TSV, use the **filename including all extensions** in
the first column and its display name in the second.

`genomes.txt`

```text
assemblies/human.fa.gz
assemblies/bonobo.fa
assemblies/chimp.fa
```

Example of input name conversions TSV:
`--name-conversions genome_names.tsv`

```text
human.fa.gz	Human
bonobo.fa   Bonobo
chimp.fa    Chimpanzee
```

```bash
ntsynt_pipeline.py --genomes genomes.txt \
    --name-conversions genome_names.tsv --prefix primates
```

### Optional inputs and settings

| Option | When to use it |
|--------|----------------|
| `--tree FILE` | Supply a Newick cladogram for the ntSynt-viz ribbon plot. Takes precedence over `--make-tree`. |
| `--make-tree` | Generate a cladogram for ntSynt-viz. With accessions, the workflow looks for mitochondrial sequences and falls back to a nuclear tree. With local assemblies, it uses a nuclear tree unless you supply mitochondrial sequences. Nuclear trees use Mash and QuickTree. |
| `--mt-genomes FASTA` and `--mt-name-conversions TSV` | With `--make-tree` in either mode, supply one multi-FASTA containing a mitochondrial sequence for each assembly. Map each mitochondrial sequence ID to its corresponding assembly display name in a two-column TSV. |
| `--haplotypes TSV` | Supply one tab-separated genome haplotype pair per line, without a header. Use two assembly accessions in accession mode or two display names from the name-conversion TSV in local-genome mode. |
| `--gene-density-track` | `--accessions` mode only. Generate a gene-density track from downloaded GFF annotations where available. |
| `--tracks TSV` | `--genome` mode only. Supply a TSV with columns `bin_id`, `seq_id`, `start`, `end`, and `track_value`. Use a path relative to the run directory. The workflow also declares this path as an output and can overwrite the file. |
| `--threads N` | Number of threads for pipeline (default 12). |
| `--dry-run` or `-n` | Print the commands for the workflow without running anything. |

Run `ntsynt_pipeline.py --help` for additional ntSynt and ntSynt-viz options.

---

## Outputs

Outputs are written under the directory where you launch the pipeline.

| Path | Contents |
|------|----------|
| `<prefix>_assemblies/` | Downloaded assemblies or links to local FASTAs, FASTA indexes, the FASTA list, and assembly statistics. |
| `ntSynt.k<K>.w<W>.synteny_blocks.tsv` | Synteny blocks. Block statistics and discontinuity counts use the same stem. |
| `mash/` | Pairwise distances for whole assemblies and for syntenic and non-syntenic regions, plus divergence plots. |
| `ntsynt-viz/` | Ribbon plot and supporting files. |
| `<prefix>_ntsynt_report.html` and `<prefix>_ntsynt_report.pdf` | Summary reports. |


# Genome Format Converters

**Authors:** Benjamin Narh-Madey<sup>1</sup>, Chris Todd Hittinger<sup>1</sup> and Antonis Rokas<sup>2</sup>

<sup>1</sup> Laboratory of Genetics, Wisconsin Energy Institute, J.F. Crow Institute for the Study of Evolution, University of Wisconsin-Madison, Madison, WI, USA<br>
<sup>2</sup> Department of Biological Sciences, Vanderbilt University, Nashville, TN, USA

**Maintainer and contact:** Benjamin Narh-Madey (narhmadey@wisc.edu)

![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)
![Version 0.2.0](https://img.shields.io/badge/version-0.2.0-green.svg)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24490381.svg)](https://doi.org/10.5281/zenodo.24490381)

gfc converts genome files between formats. It has 32 conversions in six
domains. These are sequences and reads, annotation, alignments, comparative
genomics and search, variants, and phylogenetics. Every conversion uses one
flag convention, and none calls an external program. Nine of the 32
conversions, including VCF to pseudohaploid EIGENSTRAT, have no full route
in 12 other converters we checked.

Every subcommand is benchmarked for correctness. A four-state comparison
names the conventions that make two correct files differ and reports real
disagreements. gfc matched the reference tool on all 32 tasks. The same
comparison found defects in other tools. EMBOSS seqret misplaced features,
and AGAT dropped transcripts.

This README describes version 0.2.0, the release described in the paper
(Narh-Madey, Hittinger and Rokas, submitted to *G3*).

## Table of Contents

- [Features](#features)
- [Benchmark](#benchmark)
  - [How a conversion runs](#how-a-conversion-runs)
  - [Coverage](#coverage)
  - [Correctness](#correctness)
  - [Wall time and memory](#wall-time-and-memory)
  - [Reproducing the benchmark](#reproducing-the-benchmark)
- [Installation](#installation)
- [Usage](#usage)
- [Command Reference](#command-reference)
  - [Annotation formats](#annotation-formats)
  - [Sequence formats](#sequence-formats)
  - [Alignment / mapping results](#alignment--mapping-results)
  - [Variant formats (VCF / EIGENSTRAT / PLINK)](#variant-formats-vcf--eigenstrat--plink)
  - [Phylogenetic tree formats](#phylogenetic-tree-formats)
  - [Orthology / homology](#orthology--homology)
  - [HMMER output](#hmmer-output)
- [Scripts Overview](#scripts-overview)
- [Try it on the example data](#try-it-on-the-example-data)
- [Testing](#testing)
- [Citation](#citation)
- [License](#license)
- [Contributing](#contributing)

## Features

- **Uniform interface** — 30 of the 32 subcommands accept `--input-dir` / `--output-dir` (batch mode), and 17 of those also accept `--input` / `--output` (single-file mode, with `-` for stdin/stdout where it makes sense). The other two take named inputs. `annotate-tree` takes `--tree`, `--aln` and `--output`, and `orthogroups-to-fasta` takes `--orthogroups`, `--fasta-dir` and `--output-dir`.
- **Batch processing** — convert every file of a recognised type in a directory in one call. `--pattern GLOB` restricts the set, and `--threads N` converts files in parallel worker processes, with output identical to a sequential run.
- **Fails loudly** — converters raise on malformed input and exit non-zero so pipelines can detect failure. Progress and warnings go to stderr, and data goes to stdout or the output path.
- **Lightweight** — pure Python, with no external programs. It depends on Biopython, pysam, cyvcf2, bcbio-gff, numpy and pandas. A fresh conda install is 53 packages and 387 MB.
- **Checked correctness** — all 32 subcommands are benchmarked against a reference. Executable comparators score each output as byte-identical, structurally equivalent under a named convention, not comparable, or a disagreement. A mutation test shows they catch every one of 226 planted defects. See [Benchmark](#benchmark).

## Benchmark

The benchmark asks two questions. Is gfc's output correct, and is gfc
useful next to the tools people already use? It covers all 32 subcommands.
Every script behind it is in [`benchmarks/`](benchmarks/), and the results
are archived at Zenodo
([10.5281/zenodo.24509948](https://doi.org/10.5281/zenodo.24509948)).

### How a conversion runs

![How gfc runs a conversion](https://raw.githubusercontent.com/K-nie/genome-format-converters/main/docs/figures/fig1_architecture.png)

Each call imports only the converter it needs. Converters use one of six
parsing back ends, and the number in each box is how many subcommands use
it. With `--threads N`, gfc starts one worker per input file, and the
output is identical to a sequential run.

### Coverage

![Conversions covered by gfc and by 12 other tools](https://raw.githubusercontent.com/K-nie/genome-format-converters/main/docs/figures/fig2_coverage.png)

We checked each of the 32 conversions against the documentation of 12 other
tools. BioConvert had the most full routes, with 12 of 32. A stack of six
domain tools (plink2, bcftools, EIGENSOFT, AGAT, gffread and EMBOSS) had 16
together. Nine conversions have no full route in any of the 12 tools, and
six have no route at all. The gaps lie mostly in comparative genomics and
population genetics.

gfc is also a small install. In a fresh conda environment it installed 53
packages and 387 MB. The six-tool stack installed 244 packages and 2,937 MB.

### Correctness

Correct tools can write different files. One tool writes `chr22` where
another writes `22`, or orders alleles differently. A byte comparison calls
these failures. [`benchmarks/four_state.py`](benchmarks/four_state.py)
instead gives each output one of four states against a reference.

- `byte`: byte-identical after line-ending normalisation.
- `structural`: the same content once a named convention is allowed for, such as `chrom-label`, `allele-order` or `exon-fusion`.
- `limitation`: the outputs cannot be compared on this axis, such as BED6 against BED12.
- `disagreement`: a content difference that no named convention explains.

![Four-state correctness of every tool on every task](https://raw.githubusercontent.com/K-nie/genome-format-converters/main/docs/figures/fig6_correctness.png)

We first tested the comparison itself by planting defects in gfc's output.
It flagged all 226 planted defects, on synthetic and on real inputs. These
included one changed genotype call among about 50 million. All identity and
convention-only cases also gave the expected state.

gfc then matched the reference on all eight main tasks (T1 to T8 below).
It was byte-identical on T6 and T7 and structurally equivalent on the other
six. The comparison also found three disagreements, all in other tools.
EMBOSS seqret attached every GFF3 feature to every sequence record on T3.
AGAT omitted two GRCh38 chromosome 22 transcripts from both its GTF and its
BED12 output.

| Task | Conversion | Reference | Other tools |
|---|---|---|---|
| T1 | VCF → EIGENSTRAT | convertf, after `plink2 --make-bed` | convertf alone, `plink2 --export eig` |
| T2 | VCF → PLINK binary | PLINK 1.9 | PLINK 2 |
| T3 | FASTA + GFF3 → GenBank | Biopython script | EMBOSS seqret |
| T4 | GFF3 → GTF | gffread | AGAT |
| T5 | GFF3 → BED12 | UCSC `gff3ToGenePred` + `genePredToBed` | AGAT |
| T6 | HMMER tblout → TSV | pyhmmer | none |
| T7 | Orthogroups → per-orthogroup FASTA | Python script | none |
| T8 | VCF → pseudohaploid EIGENSTRAT | the input VCF | none |

The other 24 subcommands each got their own task (E01 to E24, in
[`benchmarks/extended/`](benchmarks/extended/)). Each was run against every
other tool we found for that conversion. In seven tasks no other tool does
the full conversion, so gfc's output was checked against its input. gfc
matched the reference on all 24, with two byte-identical and 22
structurally equivalent. These first runs found defects in gfc, and all
were fixed and covered by unit tests before the final verdicts. In total,
nine gfc bugs were fixed across the benchmark.

### Wall time and memory

![Wall time and peak memory on the eight benchmark tasks](https://raw.githubusercontent.com/K-nie/genome-format-converters/main/docs/figures/fig3_time_memory.png)

gfc is slower than the dedicated C tools on large VCFs, but faster than
AGAT and EMBOSS seqret. Its peak memory stayed below 90 MB on every
unscaled input.

- **VCF tasks.** The PLINK tools were fastest. On T1, `plink2 --export eig` took 45.9 s and gfc took 327 s. gfc was 2.1 times faster than the convertf pipeline (674 s) and used 44.5 MB against convertf's 1,192 MB.
- **Annotation tasks.** On real gene models, gfc was 35 to 66 times faster than AGAT and used 6 to 17 times less memory. gffread and the UCSC chain were faster than gfc. On GRCh38 chromosome 22, gffread took 0.40 s on T4 and gfc took 1.52 s.
- **GenBank (T3).** gfc converted the whole *S. cerevisiae* R64 genome in 3.2 s. That is 76 times faster than EMBOSS seqret.
- **Pseudohaploid EIGENSTRAT (T8).** gfc took 436 s and 50 MB on the full chromosome 22 VCF. No benchmarked tool does this in one step from VCF.

![Wall time and memory on GRCh38 chromosome 22 annotation](https://raw.githubusercontent.com/K-nie/genome-format-converters/main/docs/figures/fig4_grch38_chr22.png)

The same order held as inputs grew. On T1, gfc's time grew linearly with
the number of sites, while its memory stayed near 40 MB. On 25 copies of
the chromosome 22 annotation, gfc stayed about 40 times faster than AGAT on
T4 and about 70 times faster on T5.

![Wall time against input size](https://raw.githubusercontent.com/K-nie/genome-format-converters/main/docs/figures/fig5_scaling.png)

The VCF inputs are 1000 Genomes phase 3 chromosome 22 (1,055,454 biallelic
SNPs × 2,504 samples). The annotation inputs are a Y1000+ 20-species slice
and the Ensembl 112 annotations of GRCh38 chromosome 22 and *S. cerevisiae*
R64. The R64 panels are in [`docs/figures/figS1_r64.png`](docs/figures/figS1_r64.png).
Timings are medians of 10 replicates on one idle HTCondor node.

### Reproducing the benchmark

```bash
pip install -e .
bash benchmarks/run_bench.sh                 # main tasks T1 to T8
python benchmarks/mutation_test.py           # planted-defect test, synthetic inputs
```

[`benchmarks/README.md`](benchmarks/README.md) covers the environment, the
data downloads and the extended tasks.

## Installation

### From PyPI

```bash
pip install genome-format-converters
```

The command it installs is `gfc`. The unrelated PyPI package named `gfc`
is not this tool. PyPI still has an older release (0.1.2). Until 0.2.0 is
on PyPI, install from source to get everything described here.

### From source

```bash
git clone https://github.com/K-nie/genome-format-converters.git
cd genome-format-converters
pip install -e .
```

For the test suite add the `test` extra:

```bash
pip install -e ".[test]"
```

**External dependencies.** None at runtime: no converter calls an external binary. VCF handling uses `cyvcf2` and `numpy`, BAM and indexed FASTA use `pysam`, all installed as Python packages. On Windows, `pysam`/`cyvcf2` are skipped and the VCF/BAM subcommands print a pointer to WSL or conda-forge. BLAST tabular conversion only needs BLAST+ separately if you also want to *generate* the `-outfmt 6` input — the converter itself is self-contained.

## Usage

After installation the `gfc` command becomes available. The general form is:

```bash
gfc <subcommand> --input-dir INPUT_DIR --output-dir OUTPUT_DIR [options]
# or, single-file (17 subcommands, see `gfc <subcommand> --help`):
gfc <subcommand> --input FILE --output FILE [options]
```

The output directory is created if it doesn't exist. Each subcommand processes all files with recognised extensions in the input directory. Use `--pattern '*.vcf.gz'` to restrict further, `--threads N` to parallelise, and `--force` to overwrite existing outputs.

### Getting help

```bash
gfc --help                  # list every subcommand
gfc <subcommand> --help     # detailed options for one subcommand
```

## Command Reference

### Annotation formats

| Subcommand          | Description                                      | Example |
| ------------------- | ------------------------------------------------ | ------- |
| `gff3-to-gtf`       | GFF3 → GTF                                       | `gfc gff3-to-gtf --input-dir ./gff --output-dir ./gtf` |
| `gtf-to-gff3`       | GTF → GFF3 (synthesises gene rows)               | `gfc gtf-to-gff3 --input-dir ./gtf --output-dir ./gff3` |
| `gff3-to-bed`       | GFF3 → 6-column BED                              | `gfc gff3-to-bed --input-dir ./gff --output-dir ./bed` |
| `gff3-to-bed12`     | GFF3 → BED12 (exon blocks per transcript)        | `gfc gff3-to-bed12 --input-dir ./gff --output-dir ./bed12` |
| `genbank-to-gff3`   | GenBank → GFF3                                   | `gfc genbank-to-gff3 --input-dir ./gbk --output-dir ./gff3` |
| `gff3-to-table`     | GFF3 → tab-separated feature table               | `gfc gff3-to-table --input-dir ./gff --output-dir ./tsv` |
| `gff3-to-protein`   | Extract proteins from GFF3 + FASTA               | `gfc gff3-to-protein --input-dir ./data --output-dir ./proteins` |
| `fasta-gff-to-gbk`  | Paired FASTA + GFF3 → GenBank                    | `gfc fasta-gff-to-gbk --input-dir ./data --output-dir ./gbk` |

### Sequence formats

| Subcommand             | Description                                            | Example |
| ---------------------- | ------------------------------------------------------ | ------- |
| `fasta-to-fastq`       | FASTA → FASTQ with a default quality character         | `gfc fasta-to-fastq --input-dir ./fa --output-dir ./fq` |
| `fastq-to-fasta`       | FASTQ → FASTA (drop qualities)                         | `gfc fastq-to-fasta --input-dir ./fq --output-dir ./fa` |
| `fasta-qual-to-fastq`  | Combine FASTA + QUAL into FASTQ                        | `gfc fasta-qual-to-fastq --input-dir ./data --output-dir ./fq` |
| `fastq-to-fasta-qual`  | Split FASTQ into FASTA + QUAL                          | `gfc fastq-to-fasta-qual --input-dir ./fq --output-dir ./split` |
| `fasta-to-table`       | FASTA → two-column TSV (id, sequence)                  | `gfc fasta-to-table --input-dir ./fa --output-dir ./tsv` |
| `convert-alignment`    | Convert between FASTA / PHYLIP (strict or relaxed) / NEXUS / CLUSTAL| `gfc convert-alignment --input-dir ./aln --output-dir ./phy --in-format fasta --out-format phylip` |
| `stockholm-to-fasta`   | Stockholm (Rfam / Pfam) → FASTA alignment              | `gfc stockholm-to-fasta --input-dir ./sto --output-dir ./fa` |
| `fasta-to-stockholm`   | FASTA alignment → Stockholm                            | `gfc fasta-to-stockholm --input-dir ./fa --output-dir ./sto` |

### Alignment / mapping results

| Subcommand        | Description                                         | Example |
| ----------------- | --------------------------------------------------- | ------- |
| `bam-to-bed`      | BAM / SAM → BED6                                    | `gfc bam-to-bed --input-dir ./bam --output-dir ./bed` |
| `blast-to-links`  | BLAST tabular (outfmt 6) → simplified link TSV      | `gfc blast-to-links --input-dir ./blast --output-dir ./links --min-length 100 --min-identity 30` |
| `delta-to-tab`    | MUMmer `.delta` → tabular alignment coordinates     | `gfc delta-to-tab --input-dir ./delta --output-dir ./tsv` |
| `maf-to-xmfa`     | MAF → XMFA (progressiveMauve format)                | `gfc maf-to-xmfa --input-dir ./maf --output-dir ./xmfa` |

### Variant formats (VCF / EIGENSTRAT / PLINK)

| Subcommand             | Description                                                                    | Example |
| ---------------------- | ------------------------------------------------------------------------------ | ------- |
| `vcf-to-bed`           | VCF → BED intervals                                                            | `gfc vcf-to-bed --input-dir ./vcf --output-dir ./bed` |
| `vcf-to-table`         | VCF → tab-separated table                                                      | `gfc vcf-to-table --input-dir ./vcf --output-dir ./tsv` |
| `vcf-to-consensus`     | VCF + reference FASTA → per-sample consensus FASTA                             | `gfc vcf-to-consensus --input-dir ./data --output-dir ./consensus` |
| `vcf-to-eigenstrat`    | VCF → EIGENSTRAT `.geno` / `.snp` / `.ind` (biallelic SNPs only)               | `gfc vcf-to-eigenstrat --input-dir ./vcf --output-dir ./eig --pop-map pops.tsv` |
| `vcf-to-pseudohaploid` | VCF → pseudohaploid EIGENSTRAT (one random allele per heterozygous site)       | `gfc vcf-to-pseudohaploid --input-dir ./vcf --output-dir ./eig --seed 42` |
| `vcf-to-plink`         | VCF → PLINK binary (`.bed` / `.bim` / `.fam`); shares filters with EIGENSTRAT  | `gfc vcf-to-plink --input-dir ./vcf --output-dir ./plink --min-maf 0.05` |
| `eigenstrat-to-vcf`    | EIGENSTRAT triplet → VCF (diploid, or `--haploid` for pseudohaploid data)      | `gfc eigenstrat-to-vcf --input-dir ./eig --output-dir ./vcf --ref-fasta genome.fa` |
| `vcf-to-snp-alignment` | VCF → SNP alignment for phylogenetics (relaxed PHYLIP, FASTA or NEXUS)         | `gfc vcf-to-snp-alignment --input-dir ./vcf --output-dir ./aln --min-samples 10` |

**EIGENSTRAT note.** Outputs a triplet per input VCF (`<stem>.geno`, `<stem>.snp`, `<stem>.ind`). Only biallelic SNPs are emitted. Indels, multi-allelic sites, and non-ACGT alleles are skipped per the `convertf` / `smartpca` convention. Genotype encoding is **2** = hom-ref, **1** = het, **0** = hom-alt, **9** = missing. The pseudohaploid variant draws one allele uniformly at random per site per sample, so its `.geno` file contains only 0, 2, and 9.

Useful flags on both EIGENSTRAT converters:

| Flag                  | Effect |
| --------------------- | ------ |
| `--pop-map FILE`      | Two-column TSV (sample → population) to populate column 3 of `.ind`. |
| `--sex-map FILE`      | Two-column TSV (sample → sex `M`/`F`/`U`) for column 2 of `.ind`. |
| `--chrom-map FILE`    | Two-column TSV (contig name → integer) — legacy smartpca requires integer chromosomes. |
| `--default-chrom N`   | Integer fallback for any contig not in the chrom map. |
| `--genetic-map FILE`  | PLINK-style `.map` (`chrom snp_id cM bp`) to populate the `.snp` genetic-position column. |
| `--ancestral-fasta F` | Polarize against an ancestral reference FASTA (per-site major/minor swap). |
| `--info-aa`           | Polarize using the `AA` INFO field from the VCF. |
| `--transversions-only`| Drop transitions (A↔G, C↔T) — useful against aDNA deamination. |
| `--min-maf F`         | Minimum minor-allele frequency. |
| `--max-missing F`     | Maximum fraction of missing genotypes per site. |
| `--strict-maps`       | Error instead of warn when pop/sex/chrom maps mention samples/contigs not in the VCF. |
| `--also-plink`        | Also emit PLINK-compatible `.ped` / `.map` alongside the EIGENSTRAT triplet. |
| `--seed N`            | (`vcf-to-pseudohaploid` only) reproducible random allele selection. |

**`eigenstrat-to-vcf`.** Writes the `.snp` first allele as REF and the second as ALT (2 → `0/0`, 1 → `0/1`, 0 → `1/1`, 9 → `./.`). EIGENSTRAT alleles follow the producing tool's polarisation, so pass `--ref-fasta` (indexed FASTA) to re-orient sites to the reference genome. Packed ANCESTRYMAP / TGENO `.geno` files are rejected with an explanation.

**`vcf-to-snp-alignment`.** One sequence per sample, one column per biallelic SNP. Heterozygous calls become IUPAC codes by default (`--het random` picks one allele, seeded per file with `--seed`, and `--het missing` writes `N`). `--format phylip|fasta|nexus`, `--min-samples N` drops poorly called sites, and `--drop-invariant` removes columns where all called samples share one base (useful before IQ-TREE `+ASC`).

### Phylogenetic tree formats

| Subcommand         | Description                                              | Example |
| ------------------ | -------------------------------------------------------- | ------- |
| `tree-convert`     | Convert tree formats (Newick, NEXUS, PhyloXML)           | `gfc tree-convert --input-dir ./trees --output-dir ./converted --in-format newick --out-format nexus` |
| `annotate-tree`    | Annotate a tree with alignment sequences (NEXUS output)  | `gfc annotate-tree --tree tree.nwk --aln aln.fasta --output annotated.nex` |

### Orthology / homology

| Subcommand              | Description                                                                | Example |
| ----------------------- | -------------------------------------------------------------------------- | ------- |
| `orthogroups-to-fasta`  | OrthoFinder `Orthogroups.tsv` + per-species FASTAs → one FASTA per orthogroup, with `>species\|gene` headers. | `gfc orthogroups-to-fasta --orthogroups Orthogroups.tsv --fasta-dir ./proteomes --output-dir ./ogs` |

### HMMER output

| Subcommand              | Description                                                                | Example |
| ----------------------- | -------------------------------------------------------------------------- | ------- |
| `hmmer-tblout-to-tsv`   | HMMER `--tblout` (default) or `--domtblout` (`--hmmer-format domtblout`) → structured TSV. Description-of-target column preserved. | `gfc hmmer-tblout-to-tsv --input-dir ./hmmer --output-dir ./tsv` |

## Scripts Overview

The underlying Python modules live in `src/genome_format_converters/converters/`. Each module can be imported independently, but the `gfc` CLI is the recommended entry point.

| #  | Module                              | Description                                                        | Input extensions                 | Output extension             |
| -- | ----------------------------------- | ------------------------------------------------------------------ | -------------------------------- | ---------------------------- |
| 1  | `gff3_to_gtf.py`                    | GFF3 → GTF                                                          | `.gff3`, `.gff`                  | `.gtf`                       |
| 2  | `gff3_to_bed.py`                    | GFF3 → 6-column BED                                                 | `.gff3`, `.gff`                  | `.bed`                       |
| 3  | `genbank_to_gff3.py`                | GenBank → GFF3                                                      | `.gbk`, `.gb`, `.gbff`           | `.gff3`                      |
| 4  | `gff3_to_table.py`                  | GFF3 → tab-separated feature table                                  | `.gff3`, `.gff`                  | `.tsv`                       |
| 5  | `gff3_to_protein.py`                | GFF3 + FASTA → protein FASTA (phase-aware CDS concatenation)        | `.gff3`/`.gff` + `.fasta`/`.fa`  | `.faa`                       |
| 6  | `fasta_to_fastq.py`                 | FASTA → FASTQ with default quality                                  | `.fasta`, `.fa`, `.fna`, `.fas`  | `.fastq`                     |
| 7  | `fastq_to_fasta.py`                 | FASTQ → FASTA                                                       | `.fastq`, `.fq`                  | `.fasta`                     |
| 8  | `fasta_qual_to_fastq.py`            | Combine FASTA + QUAL → FASTQ                                        | `.fasta`/`.fa` + `.qual`         | `.fastq`                     |
| 9  | `fastq_to_fasta_qual.py`            | Split FASTQ → FASTA + QUAL                                          | `.fastq`, `.fq`                  | `.fasta`, `.qual`            |
| 10 | `convert_alignment.py`              | FASTA / PHYLIP / NEXUS / CLUSTAL interconversion                    | any alignment                    | user-specified               |
| 11 | `fasta_to_table.py`                 | FASTA → two-column TSV                                              | `.fasta`, `.fa`, `.fna`, `.fas`  | `.tsv`                       |
| 12 | `bam_to_bed.py`                     | BAM / SAM → BED6                                                    | `.bam`, `.sam`                   | `.bed`                       |
| 13 | `blast_tab_to_links.py`             | BLAST tabular (outfmt 6) → link TSV                                 | `.tab`, `.tsv`                   | `.links.tsv`                 |
| 14 | `delta_to_tab.py`                   | MUMmer `.delta` → tabular                                           | `.delta`                         | `.tsv`                       |
| 15 | `maf_to_xmfa.py`                    | MAF → XMFA                                                          | `.maf`                           | `.xmfa`                      |
| 16 | `vcf_to_bed.py`                     | VCF / BCF → BED                                                     | `.vcf`, `.vcf.gz`, `.bcf`        | `.bed`                       |
| 17 | `vcf_to_table.py`                   | VCF / BCF → tab-separated table                                     | `.vcf`, `.vcf.gz`, `.bcf`        | `.tsv`                       |
| 18 | `vcf_to_consensus.py`               | VCF + reference FASTA → per-sample consensus FASTA (multi-contig, indel-aware, IUPAC for hets) | `.vcf`/`.vcf.gz` + `.fasta`/`.fa`/`.fna`/`.fas` | `.fa` |
| 19 | `vcf_to_eigenstrat.py`              | VCF / BCF → EIGENSTRAT triplet                                      | `.vcf`, `.vcf.gz`, `.bcf`        | `.geno` + `.snp` + `.ind`    |
| 20 | `vcf_to_pseudohaploid.py`           | VCF / BCF → pseudohaploid EIGENSTRAT                                | `.vcf`, `.vcf.gz`, `.bcf`        | `.geno` + `.snp` + `.ind`    |
| 21 | `tree_convert.py`                   | Newick ↔ NEXUS ↔ PhyloXML                                           | `.nwk`, `.nex`, `.xml`           | user-specified               |
| 22 | `annotate_tree.py`                  | Tree + alignment → annotated NEXUS                                  | `.nwk` + `.fasta` (aligned)      | `.nex`                       |
| 23 | `convert_all_gff_fasta_to_gbk.py`   | FASTA + GFF3 → GenBank                                              | `.fasta`/`.fa` + `.gff3`/`.gff`  | `.gbk`                       |
| 24 | `gff3_to_bed12.py`                  | GFF3 → BED12 (exon blocks per transcript)                           | `.gff3`, `.gff`                  | `.bed12`                     |
| 25 | `gtf_to_gff3.py`                    | GTF (Ensembl-style) → GFF3 with synthesised gene rows               | `.gtf`, `.gff2`                  | `.gff3`                      |
| 26 | `stockholm_to_fasta.py`             | Stockholm (Rfam/Pfam) alignments → FASTA                            | `.sto`, `.stk`, `.stockholm`     | `.fasta`                     |
| 27 | `fasta_to_stockholm.py`             | FASTA alignment → Stockholm                                         | `.fasta`, `.fa`, `.aln`          | `.sto`                       |
| 28 | `hmmer_tblout_to_tsv.py`            | HMMER `--tblout` / `--domtblout` → TSV (column schema + description) | `.tblout`, `.domtblout`, `.hmmer` | `.tsv`                      |
| 29 | `orthogroups_to_fasta.py`           | OrthoFinder `Orthogroups.tsv` + per-species FASTAs → per-OG FASTAs  | `.tsv` + FASTA dir               | one `.fa` per orthogroup     |
| 30 | `vcf_to_plink.py`                   | VCF / BCF → PLINK binary (`.bed` + `.bim` + `.fam`)                 | `.vcf`, `.vcf.gz`, `.bcf`        | `.bed` + `.bim` + `.fam`     |
| 31 | `eigenstrat_to_vcf.py`              | EIGENSTRAT triplet → VCF                                            | `.geno` + `.snp` + `.ind`        | `.vcf`                       |
| 32 | `vcf_to_snp_alignment.py`           | VCF / BCF → SNP alignment                                           | `.vcf`, `.vcf.gz`, `.bcf`        | `.phy` / `.fasta` / `.nex`   |

## Try it on the example data

`tests/test_data/` holds a small example input for every subcommand, so you
can try each one without downloading data. [`tests/test_data/README.md`](tests/test_data/README.md)
lists which file goes with which subcommand. From the repository root:

```bash
D=tests/test_data
O=gfc_demo          # each command writes into its own folder under here

# Annotation
gfc gff3-to-gtf      --input-dir $D --output-dir $O/gtf          # tiny.gtf, ensembl_biotypes.gtf
gfc gtf-to-gff3      --input-dir $D --output-dir $O/gff3         # tiny.gff3
gfc genbank-to-gff3  --input-dir $D --output-dir $O/gbk2gff      # tiny.gff3
gfc gff3-to-protein  --input-dir $D --output-dir $O/protein      # tiny.faa (tiny.fasta + tiny.gff3)
gfc fasta-gff-to-gbk --input-dir $D --output-dir $O/gbk          # tiny.gbk

# Sequences and alignments
gfc fasta-qual-to-fastq --input-dir $D --output-dir $O/fq        # test.fastq (test.fasta + test.qual)
gfc convert-alignment   --input-dir $D --output-dir $O/phy --pattern 'aln.fasta' \
                        --in-format fasta --out-format phylip    # aln.phylip
gfc stockholm-to-fasta  --input-dir $D --output-dir $O/sto2fa    # aln.fasta

# Mapping, homology and HMMER results
gfc bam-to-bed           --input-dir $D --output-dir $O/bam      # test.bed
gfc blast-to-links       --input-dir $D --output-dir $O/blast    # blast.links.tsv
gfc delta-to-tab         --input-dir $D --output-dir $O/delta    # test.tsv
gfc maf-to-xmfa          --input-dir $D --output-dir $O/xmfa     # test.xmfa
gfc hmmer-tblout-to-tsv  --input-dir $D --output-dir $O/hmmer    # scan.tsv
gfc orthogroups-to-fasta --orthogroups $D/orthogroups/Orthogroups.tsv \
                         --fasta-dir $D/orthogroups/fastas --output-dir $O/og   # OG0000000.fa, OG0000001.fa

# Variants
gfc vcf-to-eigenstrat --input-dir $D --output-dir $O/eig         # .geno/.snp/.ind per VCF
gfc eigenstrat-to-vcf --input-dir $D --output-dir $O/eig2vcf     # tiny.vcf
gfc vcf-to-plink      --input-dir $D --output-dir $O/plink       # .bed/.bim/.fam per VCF
gfc vcf-to-consensus  --input-dir $D --output-dir $O/consensus   # tiny_consensus.fa (tiny.vcf + tiny.fasta)

# Trees
gfc tree-convert  --input-dir $D --output-dir $O/nexus --in-format newick --out-format nexus
mkdir -p $O/annot
gfc annotate-tree --tree $D/test_aln.nwk --aln $D/aln.fasta --output $O/annot/aln.nex
```

Each command logs what it wrote and what it skipped to stderr. For example,
`vcf-to-eigenstrat` reports the indel it skips in `tiny.vcf`. The remaining
subcommands (`gff3-to-bed`, `gff3-to-bed12`, `gff3-to-table`,
`fasta-to-fastq`, `fastq-to-fasta`, `fastq-to-fasta-qual`, `fasta-to-table`,
`fasta-to-stockholm`, `vcf-to-bed`, `vcf-to-table`, `vcf-to-pseudohaploid`
and `vcf-to-snp-alignment`) run the same way with `--input-dir $D`. Run
`gfc examples <subcommand>` for more invocations.

## Testing

Each converter has an example input under `tests/test_data/` and tests under `tests/`. The suite also runs the benchmark's correctness mutation test. To run:

```bash
pip install -e ".[test]"
pytest -v
```

Smoke-testing a single subcommand against the bundled fixtures:

```bash
mkdir -p /tmp/gfc_out
gfc vcf-to-eigenstrat --input-dir tests/test_data --output-dir /tmp/gfc_out
ls /tmp/gfc_out  # .geno, .snp and .ind for tiny.vcf and gt_edge_cases.vcf
```

## Citation

If you use gfc, please cite the software release and the paper.

- Software: Narh-Madey B, Hittinger CT, Rokas A. genome-format-converters (gfc) version 0.2.0. Zenodo. [doi:10.5281/zenodo.24490381](https://doi.org/10.5281/zenodo.24490381)
- Benchmark results: [doi:10.5281/zenodo.24509948](https://doi.org/10.5281/zenodo.24509948)
- Paper: Narh-Madey B, Hittinger CT, Rokas A. gfc: a dependency-light command-line toolkit for cross-domain genome file conversion. Submitted to *G3*.

GitHub's "Cite this repository" button reads [`CITATION.cff`](CITATION.cff).

## License

MIT — see [`LICENSE`](LICENSE).

## Contributing

Contributions are welcome. For new converters or bug fixes, please open an issue or a pull request against [K-nie/genome-format-converters](https://github.com/K-nie/genome-format-converters). See [`CONTRIBUTING.md`](CONTRIBUTING.md) for style and workflow notes.

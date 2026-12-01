# Example inputs

Small example inputs for every `gfc` subcommand. The unit tests in `tests/`
use them, and you can run any subcommand on them to check an install. The
top-level README has a ready-to-run walkthrough under "Try it on the example
data".

Most subcommands take `--input-dir tests/test_data` and pick up the files
with the extensions they recognise. Paired inputs are matched by file stem,
for example `tiny.fasta` with `tiny.gff3`.

| File(s) | Used by |
|---|---|
| `tiny.gff3` (two-exon gene), `ensembl_biotypes.gff3` (Ensembl biotypes) | `gff3-to-gtf`, `gff3-to-bed`, `gff3-to-bed12`, `gff3-to-table` |
| `tiny.gtf` | `gtf-to-gff3` |
| `tiny.gbk` | `genbank-to-gff3` |
| `tiny.fasta` + `tiny.gff3` | `gff3-to-protein`, `fasta-gff-to-gbk` |
| `test.fasta`, `test.fastq`, `test.qual` (two reads) | `fasta-to-fastq`, `fastq-to-fasta`, `fasta-qual-to-fastq`, `fastq-to-fasta-qual`, `fasta-to-table` |
| `aln.fasta` (three aligned sequences) | `convert-alignment`, `fasta-to-stockholm`, `annotate-tree` |
| `aln.sto` | `stockholm-to-fasta` |
| `test.sam`, `test.bam`, `test.bam.bai` | `bam-to-bed` |
| `blast.tab` (BLAST `-outfmt 6`, two hits) | `blast-to-links` |
| `test.delta` (MUMmer) | `delta-to-tab` |
| `test.maf` | `maf-to-xmfa` |
| `scan.tblout` (HMMER `--tblout`, one hit) | `hmmer-tblout-to-tsv` |
| `orthogroups/Orthogroups.tsv` + `orthogroups/fastas/` | `orthogroups-to-fasta` |
| `tiny.vcf` (two SNPs, one indel), `gt_edge_cases.vcf` (missing, haploid, phased, multi-allelic and indel records) | `vcf-to-bed`, `vcf-to-table`, `vcf-to-eigenstrat`, `vcf-to-pseudohaploid`, `vcf-to-plink`, `vcf-to-snp-alignment` |
| `tiny.vcf` + `tiny.fasta` | `vcf-to-consensus` |
| `tiny.geno`, `tiny.snp`, `tiny.ind` | `eigenstrat-to-vcf` |
| `test.nwk`, `test_aln.nwk` (tree for `aln.fasta`) | `tree-convert`, `annotate-tree` |

`tiny.gtf`, `aln.sto` and the `tiny.geno/.snp/.ind` triplet were written by
`gfc` itself from `tiny.gff3`, `aln.fasta` and `tiny.vcf`.

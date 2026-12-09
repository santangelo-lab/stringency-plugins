# stringency-bulkrna

The stringency domain plugin for bulk RNA-seq, from FASTQ files to differential expression. It
teaches the engine the domain's vocabulary (object types and their extractors, the design
schema, the predicates, the wording of the echo-back); it runs no analysis. The method that
uses it is [`stringency-rnaseq`](https://github.com/santangelo-lab/stringency-rnaseq)
(pipelines `rnaseq-upstream` and `rnaseq-de`).

## What a design declares

`design.yml` carries, beside the engine's fields, the library type, because trimming, duplicate
handling and quantification all follow from how the library was made:

| `library_type` | reads | what follows |
|---|---|---|
| `paired_end` | two files per sample, full-length libraries (for example Azenta/Genewiz poly-A) | adapter trimming; duplicates marked and never removed; counts corrected for transcript length |
| `plasmidsaurus_3prime` | one file per sample, 3' end counting, a UMI in the read name | poly-X trimming; UMI deduplication; no length correction; forward-stranded |

### What the declaration check sees of the files (0.1.1)

`declare --check` runs the extractors before a project exists. The sample table's says how many
files a sample has; the reads directory's reads the names of the first 20,000 reads of each
file and says whether they carry a UMI. From the two the echo-back says what the files look
like, beside what the design declares:

    the libraries are single-end 3' end-counting libraries with UMIs (Plasmidsaurus); the files
    are one file per sample with a UMI in the read names

A person who does not know how the libraries were made is not asked to guess: the draft design
says `library_type: unknown`, and the check refuses it (`bulk.library_type_undeclared`, under
every profile) with what the files look like and where the answer is, the sequencing
provider's order confirmation or delivery report. The type is declared from that document and
the check run again, so no project is ever made with `unknown` and no design is edited after
`init`. A declared type the files contradict is refused the same way
(`bulk.library_type_contradicted`), which finds a wrong declaration while it is still a draft.

What files look like is not how a library was made, and nothing here fills the type in. The
rule (a UMI is bases after an underscore ending the first word of the read name, on at least
90% of names, no one ending on more than half) is the one `inspect-reads` applies inside the
run, where the files are also validated; the method's tests run both on the same files.

### What a protocol fixes about the reads (0.1.2)

Some settings are not a person's to choose once the library type is declared. A Plasmidsaurus
read is the transcript's sense strand, so the library is forward-stranded; and it runs into
the poly-A tail, which of the alignment pipeline's two trimmers only fastp removes. A
full-length library fixes neither.

`bulk.protocol_param_mismatch` (version 2) therefore refuses, on a 3' library, a trimmer other
than fastp and a strandedness other than forward, before the reads are trimmed. It reads the
strandedness the run would really use: a `strandedness` column in the sample table gives a
sample its own value, which the run takes over the run-wide one, so a table that says `reverse`
for a sample is judged whatever was proposed for the run. The same table is refused when the
declarations are checked (`bulk.strandedness_contradicted`), as is one with a word the pipeline
does not take, and the echo-back says when the table sets strandedness itself:

    the sample table sets strandedness itself (reverse for 2)

`factors` may be empty: a study with no declared groups ends at normalised counts
(question `processed_counts`). `organism` is free text for the report.

## Object types

| type | file | extractor | what the envelope carries |
|---|---|---|---|
| `sample_table` | CSV, one row per sample; `sample` required; `fastq_1`, `fastq_2` (names relative to the reads directory) when the run starts from reads; every other column is the design's | `bulk.sample_table@3` | `fields.columns` (dtype, levels), `fields.fastq` (the file names), `fields.strandedness` (each sample's own value, where the table has the column), `counts_per_group` per factor and unit, layout (paired, single, mixed, none), duplicate names |
| `counts_matrix` | TSV of genes by samples, gene id first, optional `gene_name`, `gene_biotype` | `bulk.counts_matrix@1` | genes, sample names, library sizes; no `fields.columns`, so init looks for no design column in it |
| `analysis_summary` | JSON object of facts a module wrote | `bulk.analysis_summary@1` | the facts that are numbers, text or booleans (a list is written as `;`-separated text) |

| `fastq_dir` | the directory of a study's FASTQ files | `bulk.fastq_dir@2` | file names, count, total size; per file, the reads read and whether their names carry a UMI |
| `genome_fasta`, `transgene_fasta` | a FASTA, gzip accepted | `bulk.genome_fasta@1`, `bulk.transgene_fasta@1` | size, the first sequence name; every name when the file is under 50 MB |
| `gene_annotation` | a GTF, gzip accepted | `bulk.gene_annotation@1` | the dialect (`ensembl`, `gencode`, `other`), the genome build its header names |

A declared input's type must be one the plugin can read, which is why the reference files and
the reads directory have extractors; they describe the file and keep no sequence (the reads
directory's reads the names of the first reads of each file, nothing more). BAM and
result directories, tables and figures are plain types with no extractor
(`spec/object-types.md`).

## Predicates

Twenty, all in `spec/predicates.md` with what each reads. In short: a library type must be
declared, and not one the files contradict, before a project is made; the reads must be what
the design declares; a proposed setting must not contradict the library type; a sample that
warns or fails QC is shown to a person before alignment and again after it; a group left with
too few replicates stops the run; a failed sample goes on only by name; the test must suit the
group sizes (DESeq2 is flagged at 30 or more per group, limma-voom below 4); a declared batch
must be in the model and the model of full rank; a correction must be in effect; a poor
dispersion fit, a misshapen p-value histogram and a one-sided global shift are flagged after
the test.

The thresholds on QC metrics are the method's parameters (a person sees and approves them);
the policy ranges the predicates read are the replicate floor and the two group-size limits:

```yaml
ranges:
  bulk.min_replicates:         {strict: [4, 1e9], standard: [3, 1e9], wide: [2, 1e9]}
  bulk.deseq2_group_size:      {strict: [0, 30],  standard: [0, 30],  wide: [0, 50]}
  bulk.voom_group_size:        {strict: [4, 1e9], standard: [4, 1e9], wide: [3, 1e9]}
  bulk.outlier_gene_fraction:  {strict: [0, 0.02], standard: [0, 0.05], wide: [0, 0.1]}
  bulk.one_direction_fraction: {strict: [0, 0.4], standard: [0, 0.5], wide: [0, 0.7]}
```

## Develop

From the repository root: `uv sync --all-groups && uv run pytest plugins/stringency-bulkrna`.
Every predicate has a must-fire and a must-pass case in `tests/test_bulkrna_predicates.py`.

## History

0.1.4 (2026-12-09): `bulk.sample_outlier@2` is not judged when no sample had enough others
in its group to be compared with (`n_outlier_assessed` 0, from `normalize-counts` 0.3.0),
where a count of zero outliers read as a clean result. Its evidence carries how many samples
were assessed and how many were not.

0.1.3 (2026-12-09): `bulk.protocol_param_mismatch@3` judges the alignment step's extra STAR
and Salmon arguments by whether the module merges them into the preset's (`align-nextflow`
0.3.0 on) or replaces it (before): merged, only a change to a 3' library's poly-A clipping is
refused; replaced, arguments that leave the clipping or `--noLengthCorrection` out are.

0.1.2 (2026-12-07): `bulk.protocol_param_mismatch@2` judges the trimmer and the strandedness
of a 3' library, the sample table's own values included; `bulk.strandedness_contradicted`
refuses such a table before a project exists; `bulk.sample_table@3` carries the values.

0.1.1 (2026-12-04): the declaration check looks at the files; a draft design may say the
library type is `unknown`.

0.1.0 (2026-12-03): first release. Needs engine 0.2.42 or later.

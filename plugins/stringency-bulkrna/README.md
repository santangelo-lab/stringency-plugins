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

`factors` may be empty: a study with no declared groups ends at normalised counts
(question `processed_counts`). `organism` is free text for the report.

## Object types

| type | file | extractor | what the envelope carries |
|---|---|---|---|
| `sample_table` | CSV, one row per sample; `sample` required; `fastq_1`, `fastq_2` (names relative to the reads directory) when the run starts from reads; every other column is the design's | `bulk.sample_table@1` | `fields.columns` (dtype, levels), `counts_per_group` per factor and unit, layout (paired, single, mixed, none), duplicate names |
| `counts_matrix` | TSV of genes by samples, gene id first, optional `gene_name`, `gene_biotype` | `bulk.counts_matrix@1` | genes, sample names, library sizes; no `fields.columns`, so init looks for no design column in it |
| `analysis_summary` | JSON object of facts a module wrote | `bulk.analysis_summary@1` | the facts that are numbers, text or booleans (a list is written as `;`-separated text) |

| `fastq_dir` | the directory of a study's FASTQ files | `bulk.fastq_dir@1` | file names, count, total size |
| `genome_fasta`, `transgene_fasta` | a FASTA, gzip accepted | `bulk.genome_fasta@1`, `bulk.transgene_fasta@1` | size, the first sequence name; every name when the file is under 50 MB |
| `gene_annotation` | a GTF, gzip accepted | `bulk.gene_annotation@1` | the dialect (`ensembl`, `gencode`, `other`), the genome build its header names |

A declared input's type must be one the plugin can read, which is why the reference files and
the reads directory have extractors; they describe the file and scan no sequence. BAM and
result directories, tables and figures are plain types with no extractor
(`spec/object-types.md`).

## Predicates

Eighteen, all in `spec/predicates.md` with what each reads. In short: the reads must be what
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

0.1.0 (2026-12-03): first release. Needs engine 0.2.42 or later.

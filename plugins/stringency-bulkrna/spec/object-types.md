# Object types

Seven types have an extractor (the README's table): the three the predicates read, and the
four a study declares as raw inputs (`fastq_dir`, `genome_fasta`, `gene_annotation`,
`transgene_fasta`), since the engine accepts a declared input only of a type the plugin can
read. The rest are plain: the engine hashes them and no predicate reads inside them.

| plain type | what it is |
|---|---|
| `nfcore_results` | the alignment pipeline's published directory: BAMs, bigWigs, Salmon output, MultiQC |
| `rank_files` | a directory of `<contrast>.rnk` files for GSEA preranked |
| `table`, `json`, `text`, `figure`, `figures` | as in every method |

## What the declaration check reads of the files

`bulk.library_type_undeclared`, `bulk.library_type_contradicted` and the echo-back read two
summaries (`library.py`): the sample table's `domain.layout` and `fields.fastq.fastq_1`, and
the reads directory's `fields.read_names`, one entry per file of `{reads, umi}` where `umi` is
true, false, or null when the file could not be read or holds under 1,000 reads. A file the
table names is looked up by that name, else by its base name when one file in the directory
has it. Summaries of the extractors before 0.1.1 carry neither field and nothing is said.

## What the gates read of a sample's own strandedness

A `strandedness` column in the sample table gives a sample its own value, and the alignment
run uses it over the run's. The sample table's extractor carries it from 0.1.2
(`bulk.sample_table@3`): `fields.strandedness` is, per word as written, `{n, samples}`, the
count and the names of the first twenty samples, and `domain.n_samples_own_strandedness` is
how many samples have one. `bulk.strandedness_contradicted` (before a project exists),
`bulk.protocol_param_mismatch` (before the reads are trimmed) and the echo-back read it
through `library.table_strandedness`. A summary written by `bulk.sample_table@2` has only the
column's distinct values (`fields.columns.strandedness.levels`): those are judged and no sample
is named.

## Facts a module writes (`analysis_summary`)

The contract between a method's modules and the predicates. A list is written as text
separated by `;` beside its count, since the extractor keeps scalars only.

| written by (operation) | facts |
|---|---|
| `inspect_reads` | `library_type_declared`, `library_type_detected`, `n_layout_mismatch`, `samples_layout_mismatch`, `n_unreadable_fastq`, `samples_unreadable_fastq`; from `inspect-reads` 0.2.0 also `library_resolution` (`resolved`, `needs_information`, `conflicting`, `unsupported`, `invalid_input`) and `library_resolution_why` |
| `review_reads` | `n_read_qc_fail`, `n_read_qc_warn`, `samples_read_qc_fail`, `samples_read_qc_warn`, `samples_fail`, `min_group_size_after_qc`, `smallest_group_after_qc` |
| `qc_samples` | `n_samples_dropped`, `samples_dropped`, `n_sample_qc_fail`, `n_sample_qc_warn`, `samples_sample_qc_fail`, `samples_sample_qc_warn`, `n_strand_mismatch`, `samples_strand_mismatch`, `samples_fail`, `min_group_size_after_qc`, `smallest_group_after_qc` |
| `normalize_counts` | `n_outlier_samples`, `samples_outlier`, `min_group_size_after_qc`, `smallest_group_after_qc` |
| `check_design` | `min_group_size`, `smallest_group`, `design_full_rank`, `rank_reason`, `n_failed_samples_unreviewed`, `failed_samples_unreviewed` |
| `test_bulk_de` | `dispersion_fit_fallback`, `outlier_gene_fraction`, `pvalue_hist_shape`, `pvalue_hist_contrasts`, `max_one_direction_fraction`, `one_direction_contrast` |

The group-size facts are absent in a study with no declared factor, and the predicates that
read them are then not judged.

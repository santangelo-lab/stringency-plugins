# Object types

Three types have an extractor (the README's table). The rest are plain: the engine hashes
them and no predicate reads inside them.

| plain type | what it is |
|---|---|
| `fastq_dir` | the directory holding a study's FASTQ files; the sample table names files inside it |
| `genome_fasta`, `gene_annotation` | the reference a study declares as inputs (FASTA, GTF; gzip accepted); the study chooses them, the method fixes none |
| `transgene_fasta` | optional extra sequences appended to the genome (a construct, spike-ins) |
| `nfcore_results` | the alignment pipeline's published directory: BAMs, bigWigs, Salmon output, MultiQC |
| `rank_files` | a directory of `<contrast>.rnk` files for GSEA preranked |
| `table`, `json`, `text`, `figure`, `figures` | as in every method |

## Facts a module writes (`analysis_summary`)

The contract between a method's modules and the predicates. A list is written as text
separated by `;` beside its count, since the extractor keeps scalars only.

| written by (operation) | facts |
|---|---|
| `inspect_reads` | `library_type_declared`, `library_type_detected`, `n_layout_mismatch`, `samples_layout_mismatch`, `n_unreadable_fastq` |
| `review_reads` | `n_read_qc_fail`, `n_read_qc_warn`, `samples_read_qc_fail`, `samples_read_qc_warn`, `samples_fail`, `min_group_size_after_qc`, `smallest_group_after_qc` |
| `qc_samples` | `n_samples_dropped`, `samples_dropped`, `n_sample_qc_fail`, `n_sample_qc_warn`, `samples_sample_qc_fail`, `samples_sample_qc_warn`, `n_strand_mismatch`, `samples_strand_mismatch`, `samples_fail`, `min_group_size_after_qc`, `smallest_group_after_qc` |
| `normalize_counts` | `n_outlier_samples`, `samples_outlier`, `min_group_size_after_qc`, `smallest_group_after_qc` |
| `check_design` | `min_group_size`, `smallest_group`, `design_full_rank`, `rank_reason`, `n_failed_samples_unreviewed`, `failed_samples_unreviewed` |
| `test_bulk_de` | `dispersion_fit_fallback`, `outlier_gene_fraction`, `pvalue_hist_shape`, `pvalue_hist_contrasts`, `max_one_direction_fraction`, `one_direction_contrast` |

The group-size facts are absent in a study with no declared factor, and the predicates that
read them are then not judged.

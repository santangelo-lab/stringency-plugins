# Predicates (0.1.0, 2026-12-03)

| id | phase | scope | default | fires when | policy range |
|---|---|---|---|---|---|
| `bulk.library_type_mismatch` | post | `inspect_reads` | block | the library type read from the FASTQ files differs from the design's, a sample's layout differs from the others', or a file cannot be read | |
| `bulk.protocol_param_mismatch` | pre | `qc_reads`, `align_quantify` | block | a `preset` naming the other library type; on a 3' library `with_umi: false` or Salmon arguments without `--noLengthCorrection`; on a full-length library `--noLengthCorrection`. `default` and empty values follow the design and are not judged | |
| `bulk.read_qc_failed` | post | `review_reads` | flag | a sample warns or fails on its reads, before alignment | |
| `bulk.group_size_after_qc` | post | `review_reads`, `qc_samples`, `normalize_counts` | block | leaving out the failed (or excluded) samples leaves a declared group below the floor | `bulk.min_replicates[band][0]`, else 3 |
| `bulk.sample_dropped` | post | `qc_samples` | flag | a sample sent to alignment is absent from the counts | |
| `bulk.sample_qc_failed` | post | `qc_samples` | flag | a sample warns or fails after alignment (assigned reads, unique and unmapped fractions, UMI deduplication, rRNA, genes detected) | |
| `bulk.strandedness_mismatch` | post | `qc_samples` | flag | a sample's strandedness disagrees with the declared or inferred one, or is undetermined | |
| `bulk.sample_outlier` | post | `normalize_counts` | flag | a sample sits apart from its group on the normalised counts | |
| `bulk.failed_sample_retained` | pre | `normalize_counts`, `test_bulk_de` | block | a failed sample is in neither `exclude_samples` nor `keep_failed_samples`; before a test, the design check counts a failed sample with no recorded decision | |
| `bulk.de_method_sample_size` | pre | `test_bulk_de` | flag | `deseq2` with the smallest group at or above the ceiling; `limma_voom` with it below the floor | `bulk.deseq2_group_size[band][1]`, else 30; `bulk.voom_group_size[band][0]`, else 4 |
| `bulk.low_replicates` | pre | `test_bulk_de` | flag | the smallest group has two or more samples but fewer than the floor | `bulk.min_replicates[band][0]`, else 3 |
| `bulk.unreplicated_contrast` | pre | `test_bulk_de` | block | a group of a contrast has fewer than two samples | |
| `bulk.covariate_omission` | pre | `test_bulk_de` | flag | the design declares a batch and `covariates` carries neither `batch` nor its name | |
| `bulk.confounded_design` | pre | `test_bulk_de` | block | the design check found the model matrix not of full rank | |
| `bulk.multiple_comparison` | pre | `test_bulk_de` | block | `p_adjust` none or off, or `fdr` of 1 or more | |
| `bulk.dispersion_fit_poor` | post | `test_bulk_de` | flag | DESeq2's parametric dispersion fit fell back to the local fit, or the count-outlier gene fraction is above the ceiling | `bulk.outlier_gene_fraction[band][1]`, else 0.05 |
| `bulk.pvalue_distribution` | post | `test_bulk_de` | flag | a contrast's p-value histogram is `hill` or `u_shape` | |
| `bulk.global_shift` | post | `test_bulk_de` | flag | more than the ceiling of tested genes are called in one direction in a contrast | `bulk.one_direction_fraction[band][1]`, else 0.5 |

Sources for the group-size limits: Li, Ge, Peng, Li and Li 2022, "Exaggerated false positives
by popular differential expression methods when analyzing human population samples", Genome
Biology 23:79; Schurch et al. 2016, "How many biological replicates are needed in an RNA-seq
experiment and which differential expression tool should you use?", RNA 22:839. The value 30 is
the lab's choice (2026-12-03), not a number either paper gives.

Not yet written: a check of sex and tissue marker genes against the sample table.

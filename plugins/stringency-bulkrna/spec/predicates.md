# Predicates (0.1.4, 2026-12-09)

| id | phase | scope | default | fires when | policy range |
|---|---|---|---|---|---|
| `bulk.library_type_undeclared` | init | `project` | block, invariant | the design declares no library type, or `unknown`. The reason says what the files look like (the two extractors' summaries) and that the provider's order confirmation or delivery report settles it | |
| `bulk.library_type_contradicted` | init | `project` | block | the declared library type is not what the files look like: the wrong number of files per sample, no UMI in the read names of a library that carries them there, or samples of more than one kind. Not judged when the files were not seen | |
| `bulk.strandedness_contradicted` | init | `project` | block | the sample table gives a sample a strandedness of its own that is not one of the pipeline's four words, or, under a library type whose protocol fixes the strand (a 3' library is forward), another strand. Not judged when no sample has a value of its own | |
| `bulk.library_type_mismatch` | post | `inspect_reads` | block | the library type read from the FASTQ files differs from the design's (a design declaring none, or `unknown`, differs from any), a sample's layout differs from the others', or a sample's files cannot be used. The reason is the inspection's sentence (`library_resolution_why`) when the module wrote one | |
| `bulk.protocol_param_mismatch` (version 3) | pre | `qc_reads`, `align_quantify` | block | a `preset` naming the other library type; on a 3' library `with_umi: false`; on a full-length library `--noLengthCorrection`. From version 2, what the protocol fixes about the reads: on a 3' library a `trimmer` other than fastp, and a strandedness other than forward, proposed for the run or written for a sample in the sample table. From version 3, the extra STAR and Salmon arguments, by what the alignment module does with them: where they are merged into the preset's (`align-nextflow` 0.3.0 on), an extra STAR argument that changes the poly-A clipping of a 3' library (`--clip3pAdapterSeq` with anything but a run of A); where they replace the preset's (earlier versions, and any module the plugin does not know), a 3' library's extra Salmon arguments without `--noLengthCorrection` and extra STAR arguments without the clipping. `default` and empty values follow the design and are not judged, and nothing is judged against a design that declares no type or `unknown` | |
| `bulk.read_qc_failed` | post | `review_reads` | flag | a sample warns or fails on its reads, before alignment | |
| `bulk.group_size_after_qc` | post | `review_reads`, `qc_samples`, `normalize_counts` | block | leaving out the failed (or excluded) samples leaves a declared group below the floor | `bulk.min_replicates[band][0]`, else 3 |
| `bulk.sample_dropped` | post | `qc_samples` | flag | a sample sent to alignment is absent from the counts | |
| `bulk.sample_qc_failed` | post | `qc_samples` | flag | a sample warns or fails after alignment (assigned reads, unique and unmapped fractions, UMI deduplication, rRNA, genes detected) | |
| `bulk.strandedness_mismatch` | post | `qc_samples` | flag | a sample's strandedness disagrees with the declared or inferred one, or is undetermined | |
| `bulk.sample_outlier` (version 2) | post | `normalize_counts` | flag | a sample sits apart from its group on the normalised counts, or a library from the other libraries of its replicate. Not judged when no sample had two others in its group to be compared with (`n_outlier_assessed` 0): none found is not none looked for | |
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

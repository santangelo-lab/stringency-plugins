"""stringency-bulkrna: domain plugin for bulk RNA-seq, FASTQ to differential expression.

Object types: `sample_table` (the sample sheet: one row per sample, its FASTQ files and the
design's columns), `counts_matrix` (genes by samples), `analysis_summary` (the facts a module
writes for the predicates), and the declared inputs `fastq_dir`, `genome_fasta`,
`gene_annotation` and `transgene_fasta`. BAMs and result directories are plain types with no
extractor (spec/object-types.md). The predicates are in spec/predicates.md; each
reads the proposed parameters, the declared design and the facts, never the data.

0.1.0 (2026-12-03): first release, written with `stringency-rnaseq` (pipelines
`rnaseq-upstream` and `rnaseq-de`).

0.1.1 (2026-12-04): the declaration check looks at the files. The reads directory's extractor
reads the names of the first reads of each file (`bulk.fastq_dir@2`) and the sample table's
carries its file names (`bulk.sample_table@2`), so the echo-back says what the files look like
beside what the design declares. A draft design may say `library_type: unknown`:
`bulk.library_type_undeclared` refuses it under every profile and says what the files look
like, and `bulk.library_type_contradicted` refuses a declared type the files contradict, both
before a project exists. `bulk.library_type_mismatch` gives the read inspection's own sentence
as its reason where `inspect-reads` 0.2.0 wrote one; it fires and passes as before, so its
version stands.

0.1.2 (2026-12-07): what a protocol fixes about the reads is checked before they are trimmed.
`bulk.protocol_param_mismatch@2` also fires, on a 3' library, on a trimmer other than fastp
and on a strandedness other than forward, proposed for the run or written for a sample in the
sample table (which the run uses over its own). The sample table's extractor carries each
sample's own strandedness (`bulk.sample_table@3`), `bulk.strandedness_contradicted` refuses
such a table, or one with a word the pipeline does not take, before a project exists, and the
echo-back says when the table sets strandedness itself.

0.1.3 (2026-12-09): `bulk.protocol_param_mismatch@3` judges the extra STAR and Salmon
arguments of the alignment step by what the module does with them. `align-nextflow` 0.3.0
merges them into the preset's, so a 3' library's Salmon arguments need not repeat
`--noLengthCorrection`, and an extra STAR argument that changes the poly-A clipping is
refused. Earlier versions replace the preset's string, where extra STAR arguments that leave
the clipping out are now refused as Salmon's without the flag already were.

0.1.4 (2026-12-09): `bulk.sample_outlier@2` tells "no outlier found" from "no outlier looked
for". A sample is compared with the others of its group and is not assessed when it has
fewer than two; `normalize-counts` 0.3.0 writes how many were and were not. When none was,
the gate is not judged, where zero outliers read as a clean result.
"""

from __future__ import annotations

from pathlib import Path

from stringency.plugins import ObjectType, Operation, Plugin, Tool

from stringency_bulkrna import phrasing
from stringency_bulkrna.schemas import (
    DEFAULTS,
    DESIGN_SCHEMA,
    OBJECTIVE_QUESTIONS,
    OPERATION_NOTES,
    OPERATIONS,
)

NAME = "stringency-bulkrna"
VERSION = "0.1.4"
_TOOLS = Path(__file__).parent / "tools"

_EXTRACTORS = {
    "sample_table": "bulk.sample_table@3",
    "counts_matrix": "bulk.counts_matrix@1",
    "analysis_summary": "bulk.analysis_summary@1",
    # what a study declares beside its sample table: an input's type must be one the plugin
    # can read, so each has a small extractor that describes the file without scanning it
    "fastq_dir": "bulk.fastq_dir@2",
    "genome_fasta": "bulk.genome_fasta@1",
    "gene_annotation": "bulk.gene_annotation@1",
    "transgene_fasta": "bulk.transgene_fasta@1",
}

PLUGIN = Plugin(
    name=NAME,
    version=VERSION,
    modes=("pipeline", "open"),
    predicates_module="stringency_bulkrna.predicates",
    operations={
        k: Operation(name=k, params_schema=v, description=OPERATION_NOTES[k])
        for k, v in OPERATIONS.items()
    },
    object_types={
        t: ObjectType(name=t, extractor=f"extract_{t}", extractor_id=eid)
        for t, eid in _EXTRACTORS.items()
    },
    design_schema=DESIGN_SCHEMA,
    objective_questions=OBJECTIVE_QUESTIONS,
    vocabularies={},
    tools={f"extract_{t}": Tool(f"extract_{t}", _TOOLS / f"extract_{t}.py") for t in _EXTRACTORS},
    defaults=DEFAULTS,
    describe=phrasing.describe,
    echo=phrasing.echo,
)

"""stringency-bulkrna: domain plugin for bulk RNA-seq, FASTQ to differential expression.

Object types: `sample_table` (the sample sheet: one row per sample, its FASTQ files and the
design's columns), `counts_matrix` (genes by samples), `analysis_summary` (the facts a module
writes for the predicates), and the declared inputs `fastq_dir`, `genome_fasta`,
`gene_annotation` and `transgene_fasta`. BAMs and result directories are plain types with no
extractor (spec/object-types.md). The predicates are in spec/predicates.md; each
reads the proposed parameters, the declared design and the facts, never the data.

0.1.0 (2026-12-03): first release, written with `stringency-rnaseq` (pipelines
`rnaseq-upstream` and `rnaseq-de`).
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
VERSION = "0.1.0"
_TOOLS = Path(__file__).parent / "tools"

_EXTRACTORS = {
    "sample_table": "bulk.sample_table@1",
    "counts_matrix": "bulk.counts_matrix@1",
    "analysis_summary": "bulk.analysis_summary@1",
    # what a study declares beside its sample table: an input's type must be one the plugin
    # can read, so each has a small extractor that describes the file without scanning it
    "fastq_dir": "bulk.fastq_dir@1",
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

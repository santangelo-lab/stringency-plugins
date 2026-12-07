"""Design schema, objective questions, defaults and operations of the bulk RNA-seq domain."""

from __future__ import annotations

from typing import Any

# How the library was made decides trimming, duplicate handling and quantification, so it is
# declared with the design and confirmed in the echo-back, never inferred silently.
LIBRARY_TYPES = ("paired_end", "plasmidsaurus_3prime")
# A person who does not know how the libraries were made says so, and is not asked to guess:
# a draft design may say `unknown`. The declaration check then says what the files look like
# and refuses the draft under every profile (`bulk.library_type_undeclared`), so the type is
# declared from the provider's report before a project exists and no project carries `unknown`.
UNDECLARED = "unknown"

DESIGN_SCHEMA: dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "stringency-bulkrna design",
    "type": "object",
    "additionalProperties": False,
    "required": ["design", "units", "replication_unit", "library_type"],
    "properties": {
        "design": {"const": 1},
        "library_type": {"enum": [*LIBRARY_TYPES, UNDECLARED]},
        "organism": {"type": "string", "minLength": 1},
        "units": {
            "type": "object",
            "required": ["observation", "sample"],
            "properties": {
                "observation": {"type": "string", "minLength": 1},
                "sample": {"type": "string", "minLength": 1},
            },
            "additionalProperties": {"type": "string", "minLength": 1},
        },
        # no factor is a counts-only study: reads to normalised counts, nothing compared
        "factors": {
            "type": "object",
            "additionalProperties": {
                "type": "object",
                "additionalProperties": False,
                "required": ["column", "levels"],
                "properties": {
                    "column": {"type": "string", "minLength": 1},
                    "levels": {"type": "array", "items": {"type": "string"}, "minItems": 1},
                },
            },
        },
        "primary_factor": {"type": "string", "minLength": 1},
        "batch": {"type": "array", "items": {"type": "string"}, "uniqueItems": True},
        "replication_unit": {"type": "string", "minLength": 1},
        "holdout": {"type": "array"},
        "source": {"type": "string"},
        "notes": {"type": "string"},
    },
}

OBJECTIVE_QUESTIONS = ("processed_counts", "differential_expression")

DEFAULTS: dict[str, Any] = {
    "min_n_per_group": 3,
    "library_types": list(LIBRARY_TYPES),
}

# Operation parameters are provisional (an open object each): the method's module schemas are
# the authority until a second method shares an operation.
_OPEN: dict[str, Any] = {"type": "object"}

OPERATION_NOTES: dict[str, str] = {
    "inspect_reads": "read the first reads of every FASTQ: layout, read length, UMI in the name",
    "qc_reads": "trim and quality-check the reads without aligning them",
    "review_reads": "score every sample's read QC and say which need a person's eye",
    "align_quantify": "align, deduplicate where the library carries UMIs, and count per gene",
    "qc_samples": "score every sample's alignment and counting QC",
    "normalize_counts": "raw, normalised and variance-stabilised count matrices and the PCA",
    "check_design": "group sizes, model rank and declared batch, before a test is proposed",
    "test_bulk_de": "differential expression between declared groups",
    "plot_de": "the figures of a differential expression result",
    "report": "a report of a finished run",
}

OPERATIONS: dict[str, dict[str, Any]] = {name: dict(_OPEN) for name in OPERATION_NOTES}

"""Domain wording: `describe(action)` for the methods paragraph, `echo` for init."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from stringency.actions import Action
from stringency.config import Design, InputsManifest, Objective

from stringency_bulkrna.library import files_look_like, table_strandedness
from stringency_bulkrna.schemas import UNDECLARED

LIBRARY_WORDS = {
    "paired_end": "paired-end, full-length libraries",
    "plasmidsaurus_3prime": "single-end 3' end-counting libraries with UMIs (Plasmidsaurus)",
}


def describe(action: Action) -> str:
    p = action.parameters
    op = action.operation
    step = f"(step {action.step_id})"
    if op == "inspect_reads":
        return f"the first reads of every FASTQ file were inspected for layout and UMIs {step}"
    if op == "qc_reads":
        # the step that settles the pipeline: the alignment step continues its run
        revision = p.get("pipeline_revision")
        said = f" (revision {revision})" if revision else ""
        return f"reads were trimmed and quality-checked with nf-core/rnaseq{said} {step}"
    if op == "review_reads":
        return f"every sample's read QC was scored against the method's thresholds {step}"
    if op == "align_quantify":
        # from align-nextflow 0.2.0 the revision is the read QC step's and is not a parameter here
        revision = p.get("pipeline_revision")
        said = (
            f"nf-core/rnaseq (revision {revision})" if revision else "the same nf-core/rnaseq run"
        )
        return f"reads were aligned with STAR and counted per gene with Salmon in {said} {step}"
    if op == "qc_samples":
        return f"every sample's alignment and counting QC was scored {step}"
    if op == "normalize_counts":
        return (
            "counts were normalised by DESeq2's median of ratios and variance-stabilised for "
            f"the principal component analysis {step}"
        )
    if op == "check_design":
        return f"group sizes and the rank of the model were checked before testing {step}"
    if op == "test_bulk_de":
        return (
            f"differential expression was tested with {p.get('method')} at an adjusted p of "
            f"{p.get('fdr')} and an absolute log2 fold change of {p.get('min_log2fc')} {step}"
        )
    if op == "plot_de":
        return f"the differential expression figures were drawn {step}"
    return f"{op} was run {step}"


def echo(
    design: Design, objective: Objective, inputs: InputsManifest, counts: Mapping[str, Any]
) -> str:
    """`counts` is the extractor output for each object input, by input name."""
    parts: list[str] = []
    for name, summary in counts.items():
        if not isinstance(summary, dict):
            continue
        dom = summary.get("domain") or {}
        if summary.get("type") == "sample_table":
            n = summary.get("n_obs")
            layout = dom.get("layout")
            said = f"{n} samples" + (f", {layout} reads" if layout else "") + f" (input {name})"
            parts.append(said)
            cpg = summary.get("counts_per_group") or {}
            for factor, levels in cpg.items():
                sizes = ", ".join(
                    f"{lvl} {max(v.values(), default=0)}" for lvl, v in levels.items()
                )
                parts.append(f"{factor}: {sizes}")
        elif summary.get("type") == "fastq_dir":
            parts.append(f"{dom.get('n_fastq')} FASTQ files, {dom.get('total_gb')} GB ({name})")
        elif summary.get("type") == "gene_annotation":
            build = dom.get("genome_build") or "no build named in the file"
            parts.append(f"annotation {name}: {dom.get('flavor')} dialect, {build}")
        elif summary.get("type") == "counts_matrix":
            parts.append(f"{summary.get('n_obs')} genes by {dom.get('n_samples')} samples ({name})")
    library = getattr(design, "library_type", None)
    if str(library or "") == UNDECLARED:
        parts.append("how the libraries were made is not declared")
    elif library:
        parts.append(f"the libraries are {LIBRARY_WORDS.get(str(library), str(library))}")
    look = files_look_like(counts)
    if look.fits:
        parts.append(f"the files are {look.words}")
    own = table_strandedness(counts)
    if own:
        # a sample's own value is used over the run's, so the person confirms it with the rest
        words = ", ".join(f"{w} for {e['n']}" if e["n"] else w for w, e in own.items())
        parts.append(f"the sample table sets strandedness itself ({words})")
    parts.append(f"the replicate is the {design.replication_unit or 'unset'}")
    if design.batch:
        parts.append(f"batch: {', '.join(design.batch)}")
    if objective.contrasts:
        for c in objective.contrasts:
            parts.append(f"the question is {c[1]} versus {c[2]} ({c[0]})")
    else:
        parts.append("no comparison is declared: the run ends at normalised counts")
    return "; ".join(parts) + "."

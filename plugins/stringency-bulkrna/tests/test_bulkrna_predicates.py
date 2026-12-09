"""Every bulk RNA predicate with a context that must fire it and one that must not."""

from __future__ import annotations

import sys
from collections.abc import Callable
from pathlib import Path

import pytest
from stringency.predicates.context import GateContext
from stringency.predicates.registry import registry

import stringency_bulkrna.predicates  # noqa: F401  (registers the predicates)

# the helpers sit beside this file; the directory is no package, so that this plugin's tests
# and the singlecell plugin's `tests` package do not share a name
sys.path.insert(0, str(Path(__file__).parent))
from bulkrna_helpers import ctx, declared, facts, own_strandedness

CtxFn = Callable[[], GateContext]
T = "test_bulk_de"
PE = {"library_type": "paired_end"}
UNKNOWN = {"library_type": "unknown"}
# what the declaration check sees of a Plasmidsaurus delivery, and of the same files after an
# SRA conversion that dropped the submitter's read names
WITH_UMI = {"a__fastq__gz": True, "b__fastq__gz": True}
NO_UMI = {"a__fastq__gz": False, "b__fastq__gz": False}

CASES: list[tuple[str, CtxFn, CtxFn]] = [
    (
        "bulk.library_type_undeclared",
        lambda: ctx("project", declared("single", **WITH_UMI), phase="init", design=UNKNOWN),
        lambda: ctx("project", declared("single", **WITH_UMI), phase="init"),
    ),
    (
        "bulk.library_type_contradicted",
        lambda: ctx("project", declared("single", **NO_UMI), phase="init"),
        lambda: ctx("project", declared("single", **WITH_UMI), phase="init"),
    ),
    (
        "bulk.strandedness_contradicted",
        lambda: ctx("project", own_strandedness(reverse=["a"]), phase="init"),
        lambda: ctx("project", own_strandedness(forward=["a", "b"]), phase="init"),
    ),
    (
        "bulk.library_type_mismatch",
        lambda: ctx(
            "inspect_reads",
            facts(library_type_declared="plasmidsaurus_3prime", library_type_detected="paired_end"),
            phase="post",
        ),
        lambda: ctx(
            "inspect_reads",
            facts(
                library_type_declared="plasmidsaurus_3prime",
                library_type_detected="plasmidsaurus_3prime",
                n_layout_mismatch=0,
            ),
            phase="post",
        ),
    ),
    (
        "bulk.protocol_param_mismatch",
        lambda: ctx("align_quantify", preset="default", with_umi="false"),
        lambda: ctx("align_quantify", preset="default", with_umi="default"),
    ),
    (
        "bulk.read_qc_failed",
        lambda: ctx("review_reads", facts(n_read_qc_fail=1, n_read_qc_warn=0), phase="post"),
        lambda: ctx("review_reads", facts(n_read_qc_fail=0, n_read_qc_warn=0), phase="post"),
    ),
    (
        "bulk.group_size_after_qc",
        lambda: ctx("qc_samples", facts(min_group_size_after_qc=2), phase="post"),
        lambda: ctx("qc_samples", facts(min_group_size_after_qc=3), phase="post"),
    ),
    (
        "bulk.sample_dropped",
        lambda: ctx("qc_samples", facts(n_samples_dropped=1, samples_dropped="s4"), phase="post"),
        lambda: ctx("qc_samples", facts(n_samples_dropped=0), phase="post"),
    ),
    (
        "bulk.sample_qc_failed",
        lambda: ctx("qc_samples", facts(n_sample_qc_fail=0, n_sample_qc_warn=2), phase="post"),
        lambda: ctx("qc_samples", facts(n_sample_qc_fail=0, n_sample_qc_warn=0), phase="post"),
    ),
    (
        "bulk.strandedness_mismatch",
        lambda: ctx("qc_samples", facts(n_strand_mismatch=1), phase="post"),
        lambda: ctx("qc_samples", facts(n_strand_mismatch=0), phase="post"),
    ),
    (
        "bulk.sample_outlier",
        lambda: ctx("normalize_counts", facts(n_outlier_samples=1), phase="post"),
        lambda: ctx("normalize_counts", facts(n_outlier_samples=0), phase="post"),
    ),
    (
        "bulk.failed_sample_retained",
        lambda: ctx("normalize_counts", facts(samples_fail="s1;s2"), exclude_samples="s1"),
        lambda: ctx(
            "normalize_counts",
            facts(samples_fail="s1;s2"),
            exclude_samples="s1",
            keep_failed_samples="s2",
        ),
    ),
    (
        "bulk.de_method_sample_size",
        lambda: ctx(T, facts(min_group_size=30), method="deseq2"),
        lambda: ctx(T, facts(min_group_size=29), method="deseq2"),
    ),
    (
        "bulk.low_replicates",
        lambda: ctx(T, facts(min_group_size=2)),
        lambda: ctx(T, facts(min_group_size=3)),
    ),
    (
        "bulk.unreplicated_contrast",
        lambda: ctx(T, facts(min_group_size=1)),
        lambda: ctx(T, facts(min_group_size=2)),
    ),
    (
        "bulk.covariate_omission",
        lambda: ctx(T, design={"batch": ["prep_day"]}, covariates=""),
        lambda: ctx(T, design={"batch": ["prep_day"]}, covariates="batch"),
    ),
    (
        "bulk.confounded_design",
        lambda: ctx(T, facts(design_full_rank=False, rank_reason="prep_day nested in genotype")),
        lambda: ctx(T, facts(design_full_rank=True)),
    ),
    (
        "bulk.multiple_comparison",
        lambda: ctx(T, p_adjust="none", fdr=0.05),
        lambda: ctx(T, p_adjust="BH", fdr=0.05),
    ),
    (
        "bulk.dispersion_fit_poor",
        lambda: ctx(T, facts(dispersion_fit_fallback=True), phase="post"),
        lambda: ctx(
            T, facts(dispersion_fit_fallback=False, outlier_gene_fraction=0.01), phase="post"
        ),
    ),
    (
        "bulk.pvalue_distribution",
        lambda: ctx(
            T, facts(pvalue_hist_shape="hill", pvalue_hist_contrasts="ko_vs_wt"), phase="post"
        ),
        lambda: ctx(T, facts(pvalue_hist_shape="ok"), phase="post"),
    ),
    (
        "bulk.global_shift",
        lambda: ctx(T, facts(max_one_direction_fraction=0.62), phase="post"),
        lambda: ctx(T, facts(max_one_direction_fraction=0.08), phase="post"),
    ),
]


def _run(pid: str, c: GateContext) -> bool:
    spec = registry.get(pid)
    assert spec is not None, pid
    return bool(spec.fn(c).fired)


@pytest.mark.parametrize("pid,fire,pass_", CASES, ids=[c[0] for c in CASES])
def test_must_fire_and_must_pass(pid: str, fire: CtxFn, pass_: CtxFn) -> None:
    assert _run(pid, fire()) is True, f"{pid} should fire"
    assert _run(pid, pass_()) is False, f"{pid} should pass"


def test_every_plugin_predicate_has_a_case() -> None:
    mine = {s.id for s in registry.all() if s.source == "stringency-bulkrna"}
    assert mine == {c[0] for c in CASES}


def test_method_sample_size_both_directions_and_the_policy_band() -> None:
    fn = registry.get("bulk.de_method_sample_size").fn  # type: ignore[union-attr]
    v = fn(ctx(T, facts(min_group_size=3), method="limma_voom"))
    assert v.fired and "deseq2 is the alternative" in (v.reason or "")
    assert not fn(ctx(T, facts(min_group_size=40), method="limma_voom")).fired
    ranges = {"bulk.deseq2_group_size": {"standard": [0, 50]}}
    assert not fn(ctx(T, facts(min_group_size=40), ranges=ranges, method="deseq2")).fired
    v = fn(ctx(T, {}, method="deseq2"))
    assert not v.fired and v.evidence["judged"] is False


def test_protocol_mismatch_by_library_type() -> None:
    fn = registry.get("bulk.protocol_param_mismatch").fn  # type: ignore[union-attr]
    no_len = "--noLengthCorrection"
    assert fn(ctx("align_quantify", design=PE, extra_salmon_quant_args=no_len)).fired
    assert fn(ctx("align_quantify", design=PE, preset="plasmidsaurus_3prime")).fired
    assert not fn(ctx("align_quantify", design=PE, preset="paired_end")).fired
    assert fn(ctx("align_quantify", extra_salmon_quant_args="--seqBias")).fired
    assert not fn(ctx("align_quantify", extra_salmon_quant_args=no_len)).fired


def test_protocol_mismatch_judges_the_trimmer_and_the_strand_of_a_3prime_library() -> None:
    """From version 2: what the protocol fixes about the reads, at the step that trims them."""
    fn = registry.get("bulk.protocol_param_mismatch").fn  # type: ignore[union-attr]
    v = fn(ctx("qc_reads", preset="default", trimmer="trimgalore", strandedness="default"))
    assert v.fired and "only fastp removes" in (v.reason or "")
    assert not fn(ctx("qc_reads", trimmer="fastp", strandedness="forward")).fired
    assert not fn(ctx("qc_reads", trimmer="default", strandedness="default")).fired
    for strand in ("reverse", "unstranded", "auto"):
        v = fn(ctx("qc_reads", trimmer="default", strandedness=strand))
        assert v.fired and v.reason == (
            f"strandedness {strand} proposed for a plasmidsaurus_3prime library, "
            "which is forward-stranded"
        )
    # the alignment step, which no longer carries a trimmer of its own, is judged the same way
    assert fn(ctx("align_quantify", strandedness="reverse")).fired
    # a full-length library is made with either strand and trimmed by either tool
    for strand in ("forward", "reverse", "unstranded", "auto"):
        assert not fn(ctx("qc_reads", design=PE, trimmer="fastp", strandedness=strand)).fired
    assert not fn(ctx("qc_reads", design=PE, trimmer="trimgalore")).fired


def test_no_outlier_found_is_not_no_outlier_looked_for() -> None:
    """Version 2. A sample with fewer than two others in its group is not assessed; when none
    was, a count of zero outliers is not a result."""
    fn = registry.get("bulk.sample_outlier").fn  # type: ignore[union-attr]
    assert registry.get("bulk.sample_outlier").version == 2  # type: ignore[union-attr]

    def after(**kv: object):  # type: ignore[no-untyped-def]
        return fn(ctx("normalize_counts", facts(**kv), phase="post"))

    v = after(n_outlier_samples=0, n_outlier_assessed=0, n_outlier_not_assessed=2)
    assert not v.fired and v.evidence["judged"] is False
    assert "no outlier was looked for" in v.evidence["why"]
    v = after(n_outlier_samples=0, n_outlier_assessed=6, n_outlier_not_assessed=0)
    assert not v.fired and "judged" not in v.evidence and v.evidence["n_assessed"] == 6
    # some assessed, some not: said, and no reason to stop a person
    v = after(
        n_outlier_samples=0,
        n_outlier_assessed=4,
        n_outlier_not_assessed=2,
        samples_outlier_not_assessed="s5;s6",
    )
    assert not v.fired and "judged" not in v.evidence
    assert v.evidence["samples_not_assessed"] == "s5;s6"
    v = after(
        n_outlier_samples=1, samples_outlier="s1", n_outlier_assessed=4, n_outlier_not_assessed=2
    )
    assert v.fired and v.reason == (
        "1 sample(s) apart from their group or their replicate's other libraries: s1; "
        "2 more could not be assessed"
    )
    # a module from before the facts existed is judged on its count alone
    assert not after(n_outlier_samples=0).fired
    assert "judged" not in after(n_outlier_samples=0).evidence
    assert after(n_outlier_samples=2, samples_outlier="a;b").fired
    assert after().evidence["judged"] is False


def test_extra_arguments_are_judged_by_what_the_module_does_with_them() -> None:
    """Version 3. `align-nextflow` merges extra STAR and Salmon arguments into the preset's
    from 0.3.0; before it, and in a module the plugin does not know, they replace them."""
    fn = registry.get("bulk.protocol_param_mismatch").fn  # type: ignore[union-attr]
    assert registry.get("bulk.protocol_param_mismatch").version == 3  # type: ignore[union-attr]
    merges, replaces = "align-nextflow@0.3.0", "align-nextflow@0.2.0"
    multimap = "--outFilterMultimapNmax 10"

    def align(module: str, **params: str):  # type: ignore[no-untyped-def]
        return fn(ctx("align_quantify", module=module, **params))

    # merged: nothing of the 3' preset can be left out, so nothing has to be repeated
    v = align(merges, extra_salmon_quant_args="--seqBias", extra_star_align_args=multimap)
    assert not v.fired and v.evidence["extra_args"] == "are merged into the preset's"
    assert not align(merges, extra_star_align_args="--clip3pAdapterSeq AAAAAAAAAA").fired
    v = align(merges, extra_star_align_args=f"{multimap} --clip3pAdapterSeq AGATCGGAAG")
    assert v.fired and v.reason == (
        "the extra STAR arguments change the poly-A clipping of a 3' library "
        "(--clip3pAdapterSeq AGATCGGAAG)"
    )
    assert align(merges, extra_star_align_args="--clip3pAdapterSeq -").fired
    # replaced: what the preset carried is gone unless the arguments carry it themselves
    v = align(replaces, extra_star_align_args=multimap)
    assert v.fired and "leave out the poly-A clipping" in (v.reason or "")
    assert not align(
        replaces, extra_star_align_args=f"{multimap} --clip3pAdapterSeq AAAAAAAA"
    ).fired
    assert align(replaces, extra_salmon_quant_args="--seqBias").fired
    assert align("some-other-aligner@1.0.0", extra_star_align_args=multimap).fired
    assert align("align-nextflow@not.a.version", extra_star_align_args=multimap).fired
    # a full-length library has no poly-A clipping to keep, under either reading
    for module in (merges, replaces):
        v = fn(ctx("align_quantify", module=module, design=PE, extra_star_align_args=multimap))
        assert not v.fired
        v = fn(ctx("align_quantify", module=module, design=PE, extra_salmon_quant_args="--seqBias"))
        assert not v.fired
    no_len = "--noLengthCorrection"
    assert fn(ctx("align_quantify", module=merges, design=PE, extra_salmon_quant_args=no_len)).fired
    # `default` is the preset's own string and is not judged
    assert not align(
        merges, extra_star_align_args="default", extra_salmon_quant_args="default"
    ).fired
    assert not align(replaces, extra_star_align_args="default").fired


def test_a_sample_tables_own_strandedness_is_judged_against_the_protocol() -> None:
    """A sample's own value is used over the run's: it is the effective one, so it is the one
    the gate reads, before a project exists and again before the reads are trimmed."""
    pre = registry.get("bulk.protocol_param_mismatch").fn  # type: ignore[union-attr]
    init = registry.get("bulk.strandedness_contradicted").fn  # type: ignore[union-attr]
    table = own_strandedness(forward=["a"], reverse=["b", "c"])
    v = pre(ctx("qc_reads", table, trimmer="default", strandedness="forward"))
    assert v.fired and v.evidence["table_strandedness"] == {"forward": 1, "reverse": 2}
    assert v.reason == (
        "the sample table gives 2 sample(s) (b, c) the strandedness reverse, which the run "
        "uses over its own; a plasmidsaurus_3prime library is forward-stranded"
    )
    v = init(ctx("project", table, phase="init"))
    assert v.fired and "2 sample(s) (b, c) the strandedness reverse" in (v.reason or "")
    # a full-length library: any of the four is a kit it can be made with
    assert not pre(ctx("qc_reads", table, design=PE, strandedness="default")).fired
    assert not init(ctx("project", table, design=PE, phase="init")).fired
    # a word the pipeline does not take is refused whatever the library type
    odd = own_strandedness(sideways=["a"])
    v = init(ctx("project", odd, design=PE, phase="init"))
    assert v.fired and "says 'sideways' for 1 sample(s) (a)" in (v.reason or "")
    # no column, or one left blank: nothing to judge
    v = init(ctx("project", own_strandedness(), phase="init"))
    assert not v.fired and v.evidence["judged"] is False
    assert not pre(ctx("qc_reads", own_strandedness(), strandedness="default")).fired
    # more than five samples: the first five are named and the rest counted
    many = own_strandedness(reverse=[f"s{i}" for i in range(8)])
    v = init(ctx("project", many, phase="init"))
    assert "8 sample(s) (s0, s1, s2, s3, s4 and 3 more)" in (v.reason or "")


def test_a_sample_table_summary_from_before_0_1_2_is_still_judged() -> None:
    """`bulk.sample_table@2` kept the column's distinct values and not the samples: a project
    made under 0.1.1 is judged on those, and the reason names no sample."""
    from stringency import hashing
    from stringency.state import ObjectState

    summary = {
        "extractor": "bulk.sample_table@2",
        "type": "sample_table",
        "fields": {"columns": {"strandedness": {"dtype": "string", "levels": ["", "reverse"]}}},
        "domain": {"layout": "single"},
    }
    digest = hashing.prefixed(hashing.hash_json(summary))
    old = {"samples": ObjectState(type="sample_table", digest=digest, summary=summary)}
    v = registry.get("bulk.protocol_param_mismatch").fn(  # type: ignore[union-attr]
        ctx("qc_reads", old, strandedness="default")
    )
    assert v.fired and "gives at least one sample the strandedness reverse" in (v.reason or "")


def test_the_methods_sentence_names_the_revision_where_it_is_decided() -> None:
    """The read QC step decides the pipeline revision; the alignment step of align-nextflow
    0.2.0 has no such parameter, and its sentence must not say `revision None`."""
    from stringency_bulkrna import phrasing

    said = phrasing.describe(ctx("qc_reads", pipeline_revision="3.28.0").action)
    assert "nf-core/rnaseq (revision 3.28.0)" in said
    said = phrasing.describe(ctx("align_quantify", strandedness="default").action)
    assert "None" not in said and "in the same nf-core/rnaseq run" in said
    said = phrasing.describe(ctx("align_quantify", pipeline_revision="3.28.0").action)
    assert "nf-core/rnaseq (revision 3.28.0)" in said


def test_the_echo_says_when_the_sample_table_sets_strandedness() -> None:
    from stringency_bulkrna import phrasing

    c = ctx("project", design=PE)
    seen = {k: v.summary for k, v in own_strandedness(reverse=["a", "b"], auto=["c"]).items()}
    said = phrasing.echo(c.design, c.objective, None, seen)  # type: ignore[arg-type]
    assert "the sample table sets strandedness itself (reverse for 2, auto for 1)" in said
    plain = {k: v.summary for k, v in own_strandedness().items()}
    assert "strandedness" not in phrasing.echo(c.design, c.objective, None, plain)  # type: ignore[arg-type]


def test_library_type_mismatch_gives_the_inspection_its_say() -> None:
    """At a block the reason is all a person sees: it is the module's sentence when there is one."""
    fn = registry.get("bulk.library_type_mismatch").fn  # type: ignore[union-attr]
    why = "1 sample(s) have files that cannot be used as they are: s2: fastq_2 not found"
    v = fn(
        ctx(
            "inspect_reads",
            facts(
                library_type_declared="paired_end",
                library_type_detected="paired_end",
                n_unreadable_fastq=1,
                samples_unreadable_fastq="s2",
                library_resolution="invalid_input",
                library_resolution_why=why,
            ),
            phase="post",
        )
    )
    assert v.fired and v.reason == why and v.evidence["resolution"] == "invalid_input"
    # facts of inspect-reads 0.1.0, which wrote no sentence: the plugin's own words
    old = facts(
        library_type_declared="paired_end", library_type_detected="paired_end", n_unreadable_fastq=2
    )
    v = fn(ctx("inspect_reads", old, phase="post"))
    assert v.fired and v.reason == "2 FASTQ file(s) could not be read"


def test_an_undeclared_type_is_refused_at_declaration_under_every_profile() -> None:
    """The reason says what the files look like and that the provider's document settles it."""
    spec = registry.get("bulk.library_type_undeclared")
    assert spec is not None and spec.invariant  # exploratory does not turn this block into a flag
    v = spec.fn(ctx("project", declared("single", **WITH_UMI), phase="init", design=UNKNOWN))
    assert v.fired and v.evidence["files_fit"] == "plasmidsaurus_3prime"
    assert "one file per sample with a UMI in the read names" in (v.reason or "")
    assert "not proof" in (v.reason or "") and "delivery report" in (v.reason or "")
    # files that are no supported type, files nobody could read, a study that starts from counts
    v = spec.fn(ctx("project", declared("single", **NO_UMI), phase="init", design=UNKNOWN))
    assert v.fired and "none of the library types" in (v.reason or "")
    v = spec.fn(ctx("project", declared("single", a__fastq=None), phase="init", design=UNKNOWN))
    assert v.fired and "could not be read" in (v.reason or "")
    v = spec.fn(ctx("project", declared("none"), phase="init", design=UNKNOWN))
    assert v.fired and "names no FASTQ files" in (v.reason or "")
    assert not spec.fn(ctx("project", {}, phase="init", design=PE)).fired


def test_a_declared_type_the_files_contradict_is_caught_at_declaration() -> None:
    fn = registry.get("bulk.library_type_contradicted").fn  # type: ignore[union-attr]
    v = fn(ctx("project", declared("paired", a__fastq=False), phase="init"))
    assert v.fired and v.reason == "the design declares plasmidsaurus_3prime; the files are " + (
        "two files per sample"
    )
    assert fn(ctx("project", declared("single", **WITH_UMI), phase="init", design=PE)).fired
    assert not fn(ctx("project", declared("paired", a__fastq=False), phase="init", design=PE)).fired
    # one sample of another kind, by the table's layout or by its read names
    assert fn(ctx("project", declared("mixed"), phase="init", design=PE)).fired
    v = fn(ctx("project", declared("single", a__fastq=True, b__fastq=False), phase="init"))
    assert v.fired and v.evidence["files_fit"] == "mixed"
    # a file the check could not tell does not decide; the rest do
    assert not fn(
        ctx("project", declared("single", a__fastq=True, b__fastq=None), phase="init")
    ).fired
    # not judged: nothing declared (the other predicate's), files not seen, a study from counts
    for objects, design in (
        (declared("single", **WITH_UMI), UNKNOWN),
        (declared("single", a__fastq=None), None),
        (declared("none"), PE),
        ({}, PE),
    ):
        v = fn(ctx("project", objects, phase="init", design=design))
        assert not v.fired and v.evidence["judged"] is False


def test_a_file_is_found_by_its_name_in_the_reads_directory() -> None:
    """The table may name a file by a path the directory lists otherwise; a unique base name is it."""
    from stringency_bulkrna.library import files_look_like

    table = {
        "type": "sample_table",
        "domain": {"layout": "single"},
        "fields": {"fastq": {"fastq_1": ["/data/run1/a.fastq.gz", "lane2/b.fastq.gz"]}},
    }
    seen = {"run1/a.fastq.gz": {"umi": True}, "lane2/b.fastq.gz": {"umi": True}}
    reads = {"type": "fastq_dir", "fields": {"read_names": seen}}
    assert files_look_like({"samples": table, "reads": reads}).fits == "plasmidsaurus_3prime"
    # two files of one base name: the table's name does not say which, so it is not told
    seen = {"x/a.fastq.gz": {"umi": True}, "y/a.fastq.gz": {"umi": False}}
    table["fields"] = {"fastq": {"fastq_1": ["a.fastq.gz"]}}
    reads = {"type": "fastq_dir", "fields": {"read_names": seen}}
    assert files_look_like({"samples": table, "reads": reads}).fits == ""
    # summaries of the extractors before 0.1.1 carry neither: nothing is said
    old = {"samples": {"type": "sample_table", "domain": {"layout": "single"}, "fields": {}}}
    assert files_look_like(old).fits == ""


def test_an_undeclared_type_that_reaches_a_run_still_stops_it() -> None:
    """Belt and braces: `unknown` is no library type for the step-01 gate either."""
    fn = registry.get("bulk.library_type_mismatch").fn  # type: ignore[union-attr]
    unknown = UNKNOWN
    seen = facts(library_type_declared="unknown", library_type_detected="plasmidsaurus_3prime")
    v = fn(ctx("inspect_reads", seen, phase="post", design=unknown))
    assert v.fired and v.evidence["declared"] == ""
    assert v.reason == "no library type is declared; the reads look like plasmidsaurus_3prime"
    # nothing is proposed against an undeclared type; the module has no preset to run it with
    v = registry.get("bulk.protocol_param_mismatch").fn(  # type: ignore[union-attr]
        ctx("align_quantify", design=unknown, preset="paired_end")
    )
    assert not v.fired and v.evidence["judged"] is False


def test_the_echo_says_when_the_library_type_is_not_declared() -> None:
    from stringency_bulkrna import phrasing

    seen = {k: v.summary for k, v in declared("single", **WITH_UMI).items()}
    c = ctx("project", design=UNKNOWN)
    said = phrasing.echo(c.design, c.objective, None, seen)  # type: ignore[arg-type]
    assert "how the libraries were made is not declared" in said
    assert "the files are one file per sample with a UMI in the read names" in said
    c = ctx("project", design=PE)
    said = phrasing.echo(c.design, c.objective, None, {})  # type: ignore[arg-type]
    assert "paired-end, full-length libraries" in said and "the files are" not in said


def test_counts_only_study_is_not_judged_on_group_size() -> None:
    fn = registry.get("bulk.group_size_after_qc").fn  # type: ignore[union-attr]
    v = fn(ctx("qc_samples", facts(n_sample_qc_fail=1), phase="post"))
    assert not v.fired and v.evidence["judged"] is False


def test_failed_sample_before_a_test_reads_the_design_check() -> None:
    fn = registry.get("bulk.failed_sample_retained").fn  # type: ignore[union-attr]
    assert fn(ctx(T, facts(n_failed_samples_unreviewed=1, failed_samples_unreviewed="s3"))).fired
    assert not fn(ctx(T, facts(n_failed_samples_unreviewed=0))).fired

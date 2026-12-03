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
from bulkrna_helpers import ctx, facts

CtxFn = Callable[[], GateContext]
T = "test_bulk_de"
PE = {"library_type": "paired_end"}

CASES: list[tuple[str, CtxFn, CtxFn]] = [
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


def test_counts_only_study_is_not_judged_on_group_size() -> None:
    fn = registry.get("bulk.group_size_after_qc").fn  # type: ignore[union-attr]
    v = fn(ctx("qc_samples", facts(n_sample_qc_fail=1), phase="post"))
    assert not v.fired and v.evidence["judged"] is False


def test_failed_sample_before_a_test_reads_the_design_check() -> None:
    fn = registry.get("bulk.failed_sample_retained").fn  # type: ignore[union-attr]
    assert fn(ctx(T, facts(n_failed_samples_unreviewed=1, failed_samples_unreviewed="s3"))).fired
    assert not fn(ctx(T, facts(n_failed_samples_unreviewed=0))).fired

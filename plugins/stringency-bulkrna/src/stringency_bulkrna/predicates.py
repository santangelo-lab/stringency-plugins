"""Bulk RNA-seq predicates (spec/predicates.md). Importing this module registers them.

Each reads the proposed parameters, the declared design, the policy's ranges and the facts a
module wrote into an `analysis_summary` object, and never the data. A fact that is absent or
not a number is not judged, and the evidence says so. Every predicate has a must-fire and a
must-pass case in `tests/test_predicates.py`.
"""

from __future__ import annotations

import re
from typing import Any

from stringency.exit_codes import ConfigError
from stringency.predicates import Disposition, GateContext, Verdict, predicate

from stringency_bulkrna.library import (
    PROTOCOL_STRANDEDNESS,
    PROTOCOL_TRIMMER,
    STRANDEDNESS_WORDS,
    Look,
    files_look_like,
    table_strandedness,
    who,
)
from stringency_bulkrna.phrasing import LIBRARY_WORDS
from stringency_bulkrna.schemas import UNDECLARED

SOURCE = "stringency-bulkrna"

THREE_PRIME = ("plasmidsaurus_3prime",)
TEST = ["test_bulk_de"]


# ---- helpers --------------------------------------------------------------------------------


def _facts(ctx: GateContext) -> dict[str, Any]:
    """The facts of every `analysis_summary` in the state, a later step's over an earlier's."""
    out: dict[str, Any] = {}
    for obj in ctx.state.objects.values():
        if obj.type == "analysis_summary":
            dom = obj.summary.get("domain", {})
            if isinstance(dom, dict):
                out.update(dom)
    return out


def _num(v: Any) -> float | None:
    try:
        return None if v is None or isinstance(v, bool) else float(v)
    except (TypeError, ValueError):
        return None


def _band(ctx: GateContext, key: str) -> list[float] | None:
    """The policy range for `key` under the project's profile, if the policy declares one."""
    try:
        return ctx.policy.range_for(key, ctx.project.profile)
    except ConfigError:
        return None


def _floor(ctx: GateContext, key: str, default: float) -> float:
    b = _band(ctx, key)
    return float(b[0]) if b else default


def _ceiling(ctx: GateContext, key: str, default: float) -> float:
    b = _band(ctx, key)
    return float(b[1]) if b else default


def _names(v: Any) -> set[str]:
    """A list of names written as text, separated by `;` or `,`."""
    return {s.strip() for s in str(v or "").replace(";", ",").split(",") if s.strip()}


def _library_type(ctx: GateContext) -> str:
    """The declared library type; empty when the design declares none or `unknown`."""
    design = ctx.state.design if isinstance(ctx.state.design, dict) else {}
    library = str(design.get("library_type") or getattr(ctx.design, "library_type", "") or "")
    return "" if library == UNDECLARED else library


def _not_judged(why: str) -> Verdict:
    return Verdict(False, None, {"judged": False, "why": why})


def _count_fact(
    ctx: GateContext, count_key: str, names_key: str, sentence: str, **more: Any
) -> Verdict:
    """Fire when the count fact is above zero; the reason names the samples."""
    facts = _facts(ctx)
    n = _num(facts.get(count_key))
    if n is None:
        return _not_judged(f"no fact {count_key}")
    ev = {count_key: int(n), names_key: facts.get(names_key, ""), **more}
    if n > 0:
        return Verdict(True, f"{int(n)} {sentence}: {facts.get(names_key, '')}".rstrip(": "), ev)
    return Verdict(False, None, ev)


# ---- the declaration ------------------------------------------------------------------------


def _summaries(ctx: GateContext) -> dict[str, Any]:
    return {name: obj.summary for name, obj in ctx.state.objects.items()}


def _look(ctx: GateContext) -> Look:
    """What the declared inputs' extractors saw of the files (library.py)."""
    return files_look_like(_summaries(ctx))


@predicate(
    id="bulk.library_type_undeclared",
    version=1,
    scope=["project"],
    phase="init",
    default=Disposition.BLOCK,
    invariant=True,
    source=SOURCE,
)
def library_type_undeclared(ctx: GateContext) -> Verdict:
    """The design declares no library type, or `unknown`. Trimming, duplicate handling and
    counting all follow from the type and no preset exists for none, so no profile lets a
    project be made without one. The reason says what the files look like, which is not proof
    of how the libraries were made, and that the provider's own document settles it."""
    library = _library_type(ctx)
    look = _look(ctx)
    ev = {"declared": library, "files_fit": look.fits, "not_seen": look.why_not_seen}
    if library:
        return Verdict(False, None, ev)
    settle = (
        "how the libraries were made is on the sequencing provider's order confirmation or "
        "delivery report, and the design declares it from that"
    )
    if look.fits in LIBRARY_WORDS:
        said = (
            f"no library type is declared. The files are {look.words}, as {look.fits} would "
            f"be ({LIBRARY_WORDS[look.fits]}); that is what the files look like, not proof of "
            f"what they are: {settle}"
        )
    elif look.fits:
        said = (
            f"no library type is declared, and the files are {look.words}, which is none of "
            f"the library types this plugin knows ({', '.join(LIBRARY_WORDS)}): {settle}"
        )
    else:
        said = f"no library type is declared ({look.why_not_seen}): {settle}"
    return Verdict(True, said, ev)


@predicate(
    id="bulk.library_type_contradicted",
    version=1,
    scope=["project"],
    phase="init",
    default=Disposition.BLOCK,
    source=SOURCE,
)
def library_type_contradicted(ctx: GateContext) -> Verdict:
    """The declared library type is not what the files look like: two files per sample under a
    single-file type, one under a paired one, no UMI in the read names of a library that
    carries them there, or samples of more than one kind. The method's first step would stop
    the run on the same thing; here it is found before a project exists, when a declaration
    is still a draft. Not judged when no type is declared (the predicate above) or when the
    files were not seen (a study that starts from counts)."""
    library = _library_type(ctx)
    look = _look(ctx)
    ev = {"declared": library, "files_fit": look.fits, "not_seen": look.why_not_seen}
    if not library:
        return _not_judged("the design declares no library_type")
    if not look.fits:
        return Verdict(False, None, {**ev, "judged": False, "why": look.why_not_seen})
    if look.fits != library:
        return Verdict(True, f"the design declares {library}; the files are {look.words}", ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.strandedness_contradicted",
    version=1,
    scope=["project"],
    phase="init",
    default=Disposition.BLOCK,
    source=SOURCE,
)
def strandedness_contradicted(ctx: GateContext) -> Verdict:
    """The sample table gives a sample a strandedness of its own that cannot be right: a word
    the alignment pipeline does not take, or, under a library type whose protocol fixes the
    strand, another strand than the protocol's. A sample's own value is used over the run's,
    so nothing would stop it before the QC of a finished alignment; and the sample table is a
    declared input, so correcting it later is a new project. Here it is found while the
    declarations are a draft. Not judged when no sample has a value of its own."""
    library = _library_type(ctx)
    own = table_strandedness(_summaries(ctx))
    ev = {"library_type": library, "table_strandedness": {w: e["n"] for w, e in own.items()}}
    if not own:
        return Verdict(False, None, {**ev, "judged": False, "why": "no sample has its own value"})
    for word, entry in own.items():
        if word not in STRANDEDNESS_WORDS:
            said = (
                f"the sample table's strandedness column says '{word}' for {who(entry)}; the "
                f"alignment pipeline takes {', '.join(STRANDEDNESS_WORDS[:-1])} or "
                f"{STRANDEDNESS_WORDS[-1]}"
            )
            return Verdict(True, said, ev)
    fixed = PROTOCOL_STRANDEDNESS.get(library)
    for word, entry in own.items():
        if fixed and word != fixed:
            said = (
                f"the sample table gives {who(entry)} the strandedness {word}, which the run "
                f"would use; a {library} library is {fixed}-stranded"
            )
            return Verdict(True, said, ev)
    return Verdict(False, None, ev)


# ---- reads ----------------------------------------------------------------------------------


@predicate(
    id="bulk.library_type_mismatch",
    version=1,
    scope=["inspect_reads"],
    phase="post",
    default=Disposition.BLOCK,
    covers=["inspect_reads.*"],
    source=SOURCE,
)
def library_type_mismatch(ctx: GateContext) -> Verdict:
    """The reads are not what the design declares: the library type read from the FASTQ files
    (`library_type_detected`: paired files, or single files with a UMI in the read name) differs
    from the declared one, a sample's files disagree with the others' (`n_layout_mismatch`), or
    a sample's files cannot be used (`n_unreadable_fastq`). A design that declares no type, or
    `unknown`, differs from whatever the files look like. Everything downstream (trimming, UMI
    deduplication, length correction) follows the declared type, so this stops the run.

    When it fires, the reason is the inspection's own sentence (`library_resolution_why`) where
    the module wrote one: at a block the reason is all a person is shown, so it has to say which
    sample, what is wrong with it, or what would confirm an undeclared type."""
    facts = _facts(ctx)
    detected = str(facts.get("library_type_detected") or "")
    if not detected:
        return _not_judged("no fact library_type_detected")
    declared = str(facts.get("library_type_declared") or "")
    declared = "" if declared == UNDECLARED else declared
    declared = declared or _library_type(ctx)
    bad_layout = _num(facts.get("n_layout_mismatch")) or 0
    unreadable = _num(facts.get("n_unreadable_fastq")) or 0
    why = str(facts.get("library_resolution_why") or "")
    ev = {
        "declared": declared,
        "detected": detected,
        "n_layout_mismatch": int(bad_layout),
        "samples_layout_mismatch": facts.get("samples_layout_mismatch", ""),
        "n_unreadable_fastq": int(unreadable),
        "samples_unreadable_fastq": facts.get("samples_unreadable_fastq", ""),
        "resolution": str(facts.get("library_resolution") or ""),
    }
    if unreadable > 0:
        return Verdict(True, why or f"{int(unreadable)} FASTQ file(s) could not be read", ev)
    if bad_layout > 0:
        said = f"{int(bad_layout)} sample(s) differ in layout from the rest"
        return Verdict(True, why or said, ev)
    if detected != declared:
        stated = f"the design declares {declared}" if declared else "no library type is declared"
        return Verdict(True, why or f"{stated}; the reads look like {detected}", ev)
    return Verdict(False, None, ev)


# The STAR option that clips a poly-A run from the 3' end of a read, which a 3' library needs:
# its reads run into the tail, and an unclipped tail aligns to any A-rich stretch of genome.
POLY_A_CLIP = "--clip3pAdapterSeq"
# The method's alignment module merges a person's extra STAR and Salmon arguments into the
# preset's, option by option, from this version on. Before it they replaced the preset's whole
# string, so leaving an option out removed it.
_MERGES_FROM = {"align-nextflow": (0, 3, 0)}


def _replaces_preset_args(ctx: GateContext) -> bool:
    """Whether the module this action runs replaces the preset's extra arguments with a
    person's. A module the plugin does not know is taken to: the stricter reading."""
    name, _, version = str(ctx.action.module or "").partition("@")
    since = _MERGES_FROM.get(name)
    try:
        return since is None or tuple(int(x) for x in version.split(".")[:3]) < since
    except ValueError:
        return True


def _options(args: str) -> dict[str, str]:
    """`--name value ...` as option to value; the last of an option given twice."""
    out: dict[str, str] = {}
    for token in re.split(r"\s+(?=--)", args.strip()):
        if token.startswith("--"):
            name, _, value = token.partition(" ")
            out[name] = value.strip()
    return out


@predicate(
    id="bulk.protocol_param_mismatch",
    version=3,
    scope=["qc_reads", "align_quantify"],
    phase="pre",
    default=Disposition.BLOCK,
    covers=[
        "align_quantify.preset",
        "align_quantify.with_umi",
        "qc_reads.preset",
        "qc_reads.trimmer",
        "qc_reads.strandedness",
        "align_quantify.extra_star_align_args",
        "align_quantify.extra_salmon_quant_args",
    ],
    source=SOURCE,
)
def protocol_param_mismatch(ctx: GateContext) -> Verdict:
    """A setting the run would use contradicts the declared library type. A 3' end-counting
    library with UMIs needs UMI deduplication (position alone cannot tell a PCR copy from a
    second molecule when every read starts at the same place) and no transcript-length
    correction (one read per molecule whatever the length); a full-length library needs the
    correction. Fires on a `preset` that names the other type, `with_umi: false` or a missing
    `--noLengthCorrection` on a 3' library, and `--noLengthCorrection` on a full-length one.

    Version 2 (0.1.2) also judges what the protocol fixes about the reads themselves
    (`library.PROTOCOL_TRIMMER`, `PROTOCOL_STRANDEDNESS`): on a 3' library a `trimmer` other
    than fastp, whose poly-X trimming is why the preset uses it, and a strandedness other than
    forward, whether proposed as the run's or written for a sample in the sample table, which
    the run uses over its own. A full-length library fixes neither.

    Version 3 (0.1.3) judges the extra STAR and Salmon arguments by what the alignment module
    does with them. From `align-nextflow` 0.3.0 they are merged into the preset's, so nothing
    of the preset can be left out: a 3' library's Salmon arguments no longer have to repeat
    `--noLengthCorrection`, and what remains to refuse is an extra STAR argument that changes
    the poly-A clipping (`--clip3pAdapterSeq` with anything but a run of A). Before that
    version, and for a module the plugin does not know, they replace the preset's string: a 3'
    library's extra arguments must then carry `--noLengthCorrection` and the clipping
    themselves, as version 2 asked of Salmon's and nothing asked of STAR's.

    `default` and empty values follow the declared type and are not judged."""
    library = _library_type(ctx)
    if not library:
        # none, or `unknown`: no preset exists to contradict, and the module stops for want of one
        return _not_judged("the design declares no library_type")
    p = ctx.action.parameters
    three_prime = library in THREE_PRIME
    preset = str(p.get("preset") or "default")
    umi = str(p.get("with_umi") if p.get("with_umi") is not None else "default").lower()
    salmon = str(p.get("extra_salmon_quant_args") or "")
    salmon = "" if salmon == "default" else salmon
    star = str(p.get("extra_star_align_args") or "")
    star = "" if star == "default" else star
    replaces = _replaces_preset_args(ctx)
    trimmer = str(p.get("trimmer") or "default")
    strand = str(p.get("strandedness") or "default")
    own = table_strandedness(_summaries(ctx))
    ev = {
        "library_type": library,
        "preset": preset,
        "with_umi": umi,
        "salmon_args": salmon,
        "star_args": star,
        "extra_args": "replace the preset's" if replaces else "are merged into the preset's",
        "trimmer": trimmer,
        "strandedness": strand,
        "table_strandedness": {w: e["n"] for w, e in own.items()},
    }
    if preset not in ("default", library):
        return Verdict(True, f"preset {preset} proposed for a {library} library", ev)
    if three_prime and umi == "false":
        return Verdict(True, "UMI deduplication switched off for a 3' library with UMIs", ev)
    if three_prime and salmon and replaces and "--noLengthCorrection" not in salmon:
        return Verdict(True, "Salmon's length correction left on for a 3' library", ev)
    if not three_prime and "--noLengthCorrection" in salmon:
        return Verdict(
            True, "Salmon's length correction switched off for a full-length library", ev
        )
    if three_prime and star:
        clip = _options(star).get(POLY_A_CLIP)
        if clip is None and replaces:
            said = (
                f"the extra STAR arguments replace the preset's and leave out the poly-A "
                f"clipping a 3' library needs ({POLY_A_CLIP})"
            )
            return Verdict(True, said, ev)
        if clip is not None and not re.fullmatch("A+", clip):
            said = (
                f"the extra STAR arguments change the poly-A clipping of a 3' library "
                f"({POLY_A_CLIP} {clip})".rstrip()
            )
            return Verdict(True, said, ev)
    fixed_trimmer = PROTOCOL_TRIMMER.get(library)
    if fixed_trimmer and trimmer not in ("default", fixed_trimmer):
        said = (
            f"trimmer {trimmer} proposed for a {library} library: its reads run into the "
            f"poly-A tail, which of the two trimmers only {fixed_trimmer} removes"
        )
        return Verdict(True, said, ev)
    fixed_strand = PROTOCOL_STRANDEDNESS.get(library)
    if fixed_strand and strand not in ("default", fixed_strand):
        said = f"strandedness {strand} proposed for a {library} library, which is {fixed_strand}"
        return Verdict(True, said + "-stranded", ev)
    for word, entry in own.items():
        if fixed_strand and word != fixed_strand:
            said = (
                f"the sample table gives {who(entry)} the strandedness {word}, which the run "
                f"uses over its own; a {library} library is {fixed_strand}-stranded"
            )
            return Verdict(True, said, ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.read_qc_failed",
    version=1,
    scope=["review_reads"],
    phase="post",
    default=Disposition.FLAG,
    covers=["review_reads.*"],
    source=SOURCE,
)
def read_qc_failed(ctx: GateContext) -> Verdict:
    """A sample warns or fails on its reads (depth, quality, reads lost to trimming) before
    anything is aligned: a person sees it and says whether it goes on. Facts `n_read_qc_fail`,
    `n_read_qc_warn` and the sample names."""
    facts = _facts(ctx)
    fail, warn = _num(facts.get("n_read_qc_fail")), _num(facts.get("n_read_qc_warn"))
    if fail is None and warn is None:
        return _not_judged("no read QC facts")
    ev = {
        "n_fail": int(fail or 0),
        "n_warn": int(warn or 0),
        "samples_fail": facts.get("samples_read_qc_fail", ""),
        "samples_warn": facts.get("samples_read_qc_warn", ""),
    }
    if (fail or 0) > 0 or (warn or 0) > 0:
        said = f"{ev['n_fail']} sample(s) fail and {ev['n_warn']} warn on read QC"
        return Verdict(True, said, ev)
    return Verdict(False, None, ev)


# ---- samples --------------------------------------------------------------------------------


@predicate(
    id="bulk.group_size_after_qc",
    version=1,
    scope=["review_reads", "qc_samples", "normalize_counts"],
    phase="post",
    default=Disposition.BLOCK,
    covers=["normalize_counts.exclude_samples", "align_quantify.exclude_samples"],
    source=SOURCE,
)
def group_size_after_qc(ctx: GateContext) -> Verdict:
    """Leaving out the samples that failed QC leaves a declared group with too few replicates:
    `min_group_size_after_qc` below the floor, policy `ranges.bulk.min_replicates[<band>][0]`,
    else 3. The run stops before more is computed for a comparison it cannot support. A study
    with no declared factor writes no such fact and is not judged."""
    facts = _facts(ctx)
    n = _num(facts.get("min_group_size_after_qc"))
    if n is None:
        return _not_judged("no fact min_group_size_after_qc (no declared groups)")
    floor = _floor(ctx, "bulk.min_replicates", 3.0)
    ev = {
        "min_group_size_after_qc": int(n),
        "smallest_group": facts.get("smallest_group_after_qc", ""),
        "floor": floor,
    }
    if n < floor:
        said = (
            f"group {ev['smallest_group']} keeps {int(n)} sample(s) after QC, "
            f"below {floor:g} replicates"
        )
        return Verdict(True, said, ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.sample_dropped",
    version=1,
    scope=["qc_samples"],
    phase="post",
    default=Disposition.FLAG,
    covers=["align_quantify.*"],
    source=SOURCE,
)
def sample_dropped(ctx: GateContext) -> Verdict:
    """A sample sent to alignment is absent from the count matrix: the alignment pipeline
    skipped it (too few reads after trimming, too few mapped) without failing."""
    return _count_fact(
        ctx, "n_samples_dropped", "samples_dropped", "sample(s) absent from the counts"
    )


@predicate(
    id="bulk.sample_qc_failed",
    version=1,
    scope=["qc_samples"],
    phase="post",
    default=Disposition.FLAG,
    covers=["qc_samples.*"],
    source=SOURCE,
)
def sample_qc_failed(ctx: GateContext) -> Verdict:
    """A sample warns or fails after alignment: reads assigned to genes, the uniquely mapped
    and unmapped fractions, the fraction kept after UMI deduplication, ribosomal RNA, genes
    detected. Facts `n_sample_qc_fail`, `n_sample_qc_warn` and the sample names."""
    facts = _facts(ctx)
    fail, warn = _num(facts.get("n_sample_qc_fail")), _num(facts.get("n_sample_qc_warn"))
    if fail is None and warn is None:
        return _not_judged("no sample QC facts")
    ev = {
        "n_fail": int(fail or 0),
        "n_warn": int(warn or 0),
        "samples_fail": facts.get("samples_sample_qc_fail", ""),
        "samples_warn": facts.get("samples_sample_qc_warn", ""),
    }
    if (fail or 0) > 0 or (warn or 0) > 0:
        said = f"{ev['n_fail']} sample(s) fail and {ev['n_warn']} warn on alignment QC"
        return Verdict(True, said, ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.strandedness_mismatch",
    version=1,
    scope=["qc_samples"],
    phase="post",
    default=Disposition.FLAG,
    covers=["align_quantify.strandedness"],
    source=SOURCE,
)
def strandedness_mismatch(ctx: GateContext) -> Verdict:
    """A sample's strandedness read from its alignments disagrees with what was declared or
    inferred from its reads, or cannot be determined (often genomic DNA)."""
    return _count_fact(
        ctx,
        "n_strand_mismatch",
        "samples_strand_mismatch",
        "sample(s) with a strandedness that disagrees or is undetermined",
    )


@predicate(
    id="bulk.sample_outlier",
    version=2,
    scope=["normalize_counts"],
    phase="post",
    default=Disposition.FLAG,
    covers=["normalize_counts.exclude_samples"],
    source=SOURCE,
)
def sample_outlier(ctx: GateContext) -> Verdict:
    """A sample sits apart from the rest of its group on the normalised counts (the module's
    rule over within-group correlation), or a library from the other libraries of its
    replicate. A person decides whether it stays; code never drops it. Facts
    `n_outlier_samples` and `samples_outlier`.

    Version 2 (0.1.4) tells "none found" from "none looked for". A sample is compared with the
    others of its group, and with fewer than two of them it is not assessed
    (`normalize-counts` 0.3.0 on: facts `n_outlier_assessed`, `n_outlier_not_assessed`,
    `samples_outlier_not_assessed`). When no sample was assessed the gate is not judged,
    where a count of zero outliers read as a clean result. Some assessed and some not does
    not fire: the evidence, and the reason when the gate fires, carry how many were not. A
    module that writes no such fact is judged as in version 1."""
    facts = _facts(ctx)
    n = _num(facts.get("n_outlier_samples"))
    if n is None:
        return _not_judged("no fact n_outlier_samples")
    assessed, left = (
        _num(facts.get("n_outlier_assessed")),
        _num(facts.get("n_outlier_not_assessed")),
    )
    ev: dict[str, Any] = {
        "n_outlier_samples": int(n),
        "samples_outlier": facts.get("samples_outlier", ""),
    }
    if assessed is not None:
        ev["n_assessed"] = int(assessed)
        ev["n_not_assessed"] = int(left or 0)
        ev["samples_not_assessed"] = facts.get("samples_outlier_not_assessed", "")
    if n > 0:
        said = f"{int(n)} sample(s) apart from their group or their replicate's other libraries"
        said = f"{said}: {ev['samples_outlier']}".rstrip(": ")
        if left:
            said += f"; {int(left)} more could not be assessed"
        return Verdict(True, said, ev)
    if assessed == 0:
        why = "no sample had two others to be compared with: no outlier was looked for"
        return Verdict(False, None, {**ev, "judged": False, "why": why})
    return Verdict(False, None, ev)


@predicate(
    id="bulk.failed_sample_retained",
    version=1,
    scope=["normalize_counts", "test_bulk_de"],
    phase="pre",
    default=Disposition.BLOCK,
    covers=["normalize_counts.exclude_samples", "normalize_counts.keep_failed_samples"],
    source=SOURCE,
)
def failed_sample_retained(ctx: GateContext) -> Verdict:
    """A sample that failed QC would go on without a person having said so. Before
    normalisation: a name in the fact `samples_fail` that is in neither `exclude_samples` nor
    `keep_failed_samples`. Before a test: `n_failed_samples_unreviewed` above zero (the design
    check's count of failed samples in the table with no recorded decision)."""
    facts = _facts(ctx)
    p = ctx.action.parameters
    if ctx.action.operation == "normalize_counts":
        failed = _names(facts.get("samples_fail"))
        decided = _names(p.get("exclude_samples")) | _names(p.get("keep_failed_samples"))
        left = sorted(failed - decided)
        ev = {"samples_fail": sorted(failed), "undecided": left}
        if left:
            said = f"{len(left)} failed sample(s) neither excluded nor kept by name"
            return Verdict(True, f"{said}: {', '.join(left)}", ev)
        return Verdict(False, None, ev)
    return _count_fact(
        ctx,
        "n_failed_samples_unreviewed",
        "failed_samples_unreviewed",
        "failed sample(s) in the table with no recorded decision",
    )


# ---- the test -------------------------------------------------------------------------------


@predicate(
    id="bulk.de_method_sample_size",
    version=1,
    scope=TEST,
    phase="pre",
    default=Disposition.FLAG,
    covers=["test_bulk_de.method"],
    source=SOURCE,
)
def de_method_sample_size(ctx: GateContext) -> Verdict:
    """The test does not suit the group sizes. DESeq2 proposed when the smallest group of any
    contrast (`min_group_size`) is at or above the ceiling, policy
    `ranges.bulk.deseq2_group_size[<band>][1]`, else 30: negative binomial methods exceed their
    nominal false discovery rate on population-scale groups, where outlier samples break the
    model (Li et al. 2022, Genome Biology 23:79), and limma-voom is the alternative. Or
    limma-voom proposed when the smallest group is below the floor,
    `ranges.bulk.voom_group_size[<band>][0]`, else 4: its variance estimates are weak on two or
    three replicates (Schurch et al. 2016, RNA 22:839), and DESeq2 is the alternative."""
    n = _num(_facts(ctx).get("min_group_size"))
    method = str(ctx.action.parameters.get("method") or "deseq2")
    if n is None:
        return _not_judged("no fact min_group_size")
    ceiling = _ceiling(ctx, "bulk.deseq2_group_size", 30.0)
    floor = _floor(ctx, "bulk.voom_group_size", 4.0)
    ev = {
        "method": method,
        "min_group_size": int(n),
        "deseq2_ceiling": ceiling,
        "voom_floor": floor,
    }
    if method == "deseq2" and n >= ceiling:
        said = (
            f"DESeq2 proposed with {int(n)} samples in the smallest group (at or above "
            f"{ceiling:g}); limma_voom is the alternative"
        )
        return Verdict(True, said, ev)
    if method == "limma_voom" and n < floor:
        said = (
            f"limma-voom proposed with {int(n)} samples in the smallest group (below "
            f"{floor:g}); deseq2 is the alternative"
        )
        return Verdict(True, said, ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.low_replicates",
    version=1,
    scope=TEST,
    phase="pre",
    default=Disposition.FLAG,
    covers=["test_bulk_de.*"],
    source=SOURCE,
)
def low_replicates(ctx: GateContext) -> Verdict:
    """A contrast has few replicates: `min_group_size` of two or more but below the floor,
    policy `ranges.bulk.min_replicates[<band>][0]`, else 3. A person signs off the test."""
    facts = _facts(ctx)
    n = _num(facts.get("min_group_size"))
    if n is None:
        return _not_judged("no fact min_group_size")
    floor = _floor(ctx, "bulk.min_replicates", 3.0)
    ev = {
        "min_group_size": int(n),
        "smallest_group": facts.get("smallest_group", ""),
        "floor": floor,
    }
    if 2 <= n < floor:
        said = f"group {ev['smallest_group']} has {int(n)} replicates, below {floor:g}"
        return Verdict(True, said, ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.unreplicated_contrast",
    version=1,
    scope=TEST,
    phase="pre",
    default=Disposition.BLOCK,
    covers=["test_bulk_de.*"],
    source=SOURCE,
)
def unreplicated_contrast(ctx: GateContext) -> Verdict:
    """A contrast has a group of one sample (or none): no dispersion can be estimated for it,
    so no test is run. Fold changes of such a pair are a description, not a result."""
    facts = _facts(ctx)
    n = _num(facts.get("min_group_size"))
    if n is None:
        return _not_judged("no fact min_group_size")
    ev = {"min_group_size": int(n), "smallest_group": facts.get("smallest_group", "")}
    if n < 2:
        return Verdict(True, f"group {ev['smallest_group']} has {int(n)} sample(s)", ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.covariate_omission",
    version=1,
    scope=TEST,
    phase="pre",
    default=Disposition.FLAG,
    covers=["test_bulk_de.covariates"],
    source=SOURCE,
)
def covariate_omission(ctx: GateContext) -> Verdict:
    """The design declares a batch variable and the model does not carry it: `covariates` holds
    neither the word `batch` (the module's token for the declared batch) nor the variable's
    name. The person says whether it is confounded with the groups or belongs in the model."""
    declared = [str(b) for b in (ctx.design.batch or [])]
    if not declared:
        return Verdict(False, None, {"declared_batch": []})
    terms = _names(ctx.action.parameters.get("covariates"))
    missing = [] if "batch" in terms else [b for b in declared if b not in terms]
    ev = {"declared_batch": declared, "covariates": sorted(terms), "missing": missing}
    if missing:
        return Verdict(True, f"declared batch not in the model: {', '.join(missing)}", ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.confounded_design",
    version=1,
    scope=TEST,
    phase="pre",
    default=Disposition.BLOCK,
    covers=["test_bulk_de.covariates"],
    source=SOURCE,
)
def confounded_design(ctx: GateContext) -> Verdict:
    """The model matrix is not of full rank (`design_full_rank` false, written by the design
    check): a covariate is nested in the tested groups, so their effects cannot be separated."""
    facts = _facts(ctx)
    full = facts.get("design_full_rank")
    if not isinstance(full, bool):
        return _not_judged("no fact design_full_rank")
    ev = {"design_full_rank": full, "why": facts.get("rank_reason", "")}
    if not full:
        return Verdict(True, f"the model is not of full rank: {ev['why']}".rstrip(": "), ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.multiple_comparison",
    version=1,
    scope=TEST,
    phase="pre",
    default=Disposition.BLOCK,
    covers=["test_bulk_de.p_adjust", "test_bulk_de.fdr"],
    source=SOURCE,
)
def multiple_comparison(ctx: GateContext) -> Verdict:
    """No multiple-testing correction in effect: `p_adjust` none or off, or `fdr` of 1 or more."""
    p = ctx.action.parameters
    adjust = str(p.get("p_adjust") or "BH").lower()
    fdr = _num(p.get("fdr"))
    ev = {"p_adjust": adjust, "fdr": fdr}
    if adjust in ("none", "off", "false") or (fdr is not None and fdr >= 1):
        return Verdict(True, "no multiple-testing correction in effect", ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.dispersion_fit_poor",
    version=1,
    scope=TEST,
    phase="post",
    default=Disposition.FLAG,
    covers=["test_bulk_de.method"],
    source=SOURCE,
)
def dispersion_fit_poor(ctx: GateContext) -> Verdict:
    """The count model fits badly: DESeq2's parametric dispersion trend failed and the local
    fit was used (`dispersion_fit_fallback` true), or the fraction of genes flagged as count
    outliers (`outlier_gene_fraction`) is above the ceiling, policy
    `ranges.bulk.outlier_gene_fraction[<band>][1]`, else 0.05."""
    facts = _facts(ctx)
    fallback = facts.get("dispersion_fit_fallback")
    frac = _num(facts.get("outlier_gene_fraction"))
    if not isinstance(fallback, bool) and frac is None:
        return _not_judged("no dispersion facts")
    ceiling = _ceiling(ctx, "bulk.outlier_gene_fraction", 0.05)
    ev = {"dispersion_fit_fallback": fallback, "outlier_gene_fraction": frac, "ceiling": ceiling}
    if fallback is True:
        return Verdict(True, "the parametric dispersion fit failed; the local fit was used", ev)
    if frac is not None and frac > ceiling:
        return Verdict(True, f"{frac:.1%} of genes are count outliers, above {ceiling:.0%}", ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.pvalue_distribution",
    version=1,
    scope=TEST,
    phase="post",
    default=Disposition.FLAG,
    covers=["test_bulk_de.covariates", "test_bulk_de.method"],
    source=SOURCE,
)
def pvalue_distribution(ctx: GateContext) -> Verdict:
    """The p-values of a contrast are not shaped as a sound test's are (flat, or flat with a
    peak near zero): `pvalue_hist_shape` is `hill` or `u_shape`, the module's rule over the
    histogram, which points at a missing covariate or a wrong variance model."""
    facts = _facts(ctx)
    shape = str(facts.get("pvalue_hist_shape") or "")
    if not shape:
        return _not_judged("no fact pvalue_hist_shape")
    ev = {"pvalue_hist_shape": shape, "contrasts": facts.get("pvalue_hist_contrasts", "")}
    if shape in ("hill", "u_shape"):
        return Verdict(True, f"p-value histogram is {shape} for {ev['contrasts']}".rstrip(), ev)
    return Verdict(False, None, ev)


@predicate(
    id="bulk.global_shift",
    version=1,
    scope=TEST,
    phase="post",
    default=Disposition.FLAG,
    covers=["test_bulk_de.*"],
    source=SOURCE,
)
def global_shift(ctx: GateContext) -> Verdict:
    """More than the ceiling of the tested genes are called in one direction in a contrast
    (`max_one_direction_fraction`; policy `ranges.bulk.one_direction_fraction[<band>][1]`, else
    0.5). Median-of-ratios and TMM normalisation assume most genes do not change; a global
    shift breaks that, and the fold changes are then relative to a moving centre."""
    facts = _facts(ctx)
    frac = _num(facts.get("max_one_direction_fraction"))
    if frac is None:
        return _not_judged("no fact max_one_direction_fraction")
    ceiling = _ceiling(ctx, "bulk.one_direction_fraction", 0.5)
    ev = {
        "max_one_direction_fraction": frac,
        "contrast": facts.get("one_direction_contrast", ""),
        "ceiling": ceiling,
    }
    if frac > ceiling:
        said = f"{frac:.0%} of tested genes move one way in {ev['contrast']}, above {ceiling:.0%}"
        return Verdict(True, said, ev)
    return Verdict(False, None, ev)

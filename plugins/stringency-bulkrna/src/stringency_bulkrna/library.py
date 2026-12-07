"""What a study's files look like, from the two extractor summaries the declaration check has.

The sample table says which files belong to a sample (one, or two). The reads directory says,
for each file, whether the names of its first reads carry a UMI. Together they say which
supported library type the files look like, before a project exists: so a person who does not
know how their libraries were made is told what the files are and which document settles it,
and a declared type the files contradict is caught while it costs nothing to correct.

What files look like is not how a library was made. Plasmidsaurus sequences asymmetric pairs
and delivers one file per sample with the UMI moved into the read name; a file count is how a
delivery was written. The library type is declared from the provider's order or delivery report.

The same rule is applied to the same reads inside the run by the method's first step
(`inspect-reads` in stringency-rnaseq, from its presets' `delivery` blocks), which also
validates the files. The method's test runs both on the same files and fails when they differ.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

# The words for what was seen, by what it fits. `single_end_no_umi` and `mixed` fit no library
# type the method runs.
SEEN_WORDS = {
    "paired_end": "two files per sample",
    "plasmidsaurus_3prime": "one file per sample with a UMI in the read names",
    "single_end_no_umi": "one file per sample with no UMI in the read names",
    "mixed": "not of one kind (some samples differ from the others)",
}


@dataclass(frozen=True)
class Look:
    """`fits` is a library type, `single_end_no_umi`, `mixed`, or empty when the files were
    not seen (no FASTQ columns, no reads directory, read names that could not be told)."""

    fits: str
    why_not_seen: str = ""

    @property
    def words(self) -> str:
        return SEEN_WORDS.get(self.fits, "")


def _of_type(objects: Mapping[str, Any], kind: str) -> Mapping[str, Any]:
    for summary in objects.values():
        if isinstance(summary, Mapping) and summary.get("type") == kind:
            return summary
    return {}


def files_look_like(objects: Mapping[str, Any]) -> Look:
    """`objects` is the extractor output of each declared input, by input name."""
    table = _of_type(objects, "sample_table")
    layout = str((table.get("domain") or {}).get("layout") or "none")
    if layout == "none":
        return Look("", "the sample table names no FASTQ files")
    if layout == "mixed":
        return Look("mixed")
    if layout == "paired":
        return Look("paired_end")
    # one file per sample: with a UMI in its read names, or without
    seen = (_of_type(objects, "fastq_dir").get("fields") or {}).get("read_names") or {}
    by_base: dict[str, list[Any]] = {}
    for name, entry in seen.items():
        by_base.setdefault(name.rsplit("/", 1)[-1], []).append(entry)
    told: list[bool] = []
    for name in ((table.get("fields") or {}).get("fastq") or {}).get("fastq_1") or []:
        same_base = by_base.get(str(name).rsplit("/", 1)[-1], [])
        entry = seen.get(name) or (same_base[0] if len(same_base) == 1 else None)
        if isinstance(entry, Mapping) and isinstance(entry.get("umi"), bool):
            told.append(entry["umi"])
    if not told:
        return Look("", "the read names of the samples' files could not be read")
    if all(told):
        return Look("plasmidsaurus_3prime")
    return Look("mixed" if any(told) else "single_end_no_umi")


# ---- what a protocol fixes ------------------------------------------------------------------

# The words the alignment pipeline takes for a sample's strandedness.
STRANDEDNESS_WORDS = ("forward", "reverse", "unstranded", "auto")
# A Plasmidsaurus read is the transcript's sense strand. It runs into the poly-A tail, and into
# poly-G where a two-colour instrument's signal ends; of the pipeline's two trimmers only fastp
# removes those (its poly-X trimming). A full-length library fixes neither: its strand is the
# kit's, and both trimmers remove its adapters.
PROTOCOL_STRANDEDNESS = {"plasmidsaurus_3prime": "forward"}
PROTOCOL_TRIMMER = {"plasmidsaurus_3prime": "fastp"}


def table_strandedness(objects: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    """The strandedness the sample table gives samples of their own, by the word written:
    `{n, samples}`, the count and the first names. The alignment run uses a sample's own value
    over the run's. The names come from `bulk.sample_table@3`; an earlier summary kept only the
    column's distinct values, so the count is then 0 and no sample is named."""
    fields = _of_type(objects, "sample_table").get("fields") or {}
    own = fields.get("strandedness")
    if isinstance(own, Mapping):
        return {
            str(word): {
                "n": int(e.get("n") or 0),
                "samples": [str(s) for s in e.get("samples") or []],
            }
            for word, e in own.items()
            if isinstance(e, Mapping)
        }
    column = (fields.get("columns") or {}).get("strandedness") or {}
    levels = column.get("levels") if isinstance(column, Mapping) else None
    return {str(w).strip(): {"n": 0, "samples": []} for w in levels or [] if str(w).strip()}


def who(entry: Mapping[str, Any]) -> str:
    """The samples of one `table_strandedness` entry, in words: the first five by name."""
    names = list(entry.get("samples") or [])
    n = int(entry.get("n") or 0)
    if not names:
        return "at least one sample"
    more = f" and {n - 5} more" if n > 5 else ""
    return f"{n} sample(s) ({', '.join(names[:5])}{more})"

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

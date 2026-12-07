#!/usr/bin/env python3
"""State extractor for object type `sample_table`: the sample sheet, a CSV (or TSV) with one
row per sample. `sample` is required; `fastq_1` and `fastq_2` name the reads when the table
starts a run from FASTQ; every other column is the design's (group, batch, animal).
Standard library only.

usage: extract_sample_table.py <samples.csv> <design.json>
Prints the envelope: n_obs (samples), fields.columns (dtype, n_unique, the levels of a text
column of fifty or fewer values), fields.fastq (the file names of the first 500 rows, by
column), fields.strandedness (where a `strandedness` column gives samples a value of their own:
per word written, how many samples and the names of the first twenty), counts_per_group (per
factor and level, the distinct values of each unit column), and domain: layout (paired, single,
mixed, none), duplicate and missing sample names. FASTQ names are relative to the study's reads
directory, a separate input, so whether the files exist and can be read is the method's first
step's to say, not this tool's; the names are carried so the declaration check can look each
sample's files up in what the reads directory's extractor saw. A sample's own strandedness is
used by the alignment run over the run's, so it is carried for the gates to check against the
declared library type before anything runs.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict


def dtype(values: list[str]) -> str:
    try:
        for v in values:
            if v != "":
                float(v)
        return "number"
    except ValueError:
        return "string"


def main(argv: list[str]) -> int:
    path, design_path = argv[1], argv[2]
    with open(design_path) as f:
        design = json.load(f)
    delim = "\t" if path.endswith((".tsv", ".txt")) else ","
    with open(path, newline="") as f:
        rows = list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter=delim))
    columns = list(rows[0].keys()) if rows else []
    fields: dict[str, dict] = {}
    for c in columns:
        vals = [r[c] or "" for r in rows]
        entry: dict = {"dtype": dtype(vals), "n_unique": len(set(vals))}
        if entry["dtype"] == "string" and entry["n_unique"] <= 50:
            entry["levels"] = sorted(set(vals))
        fields[c] = entry

    units = {k: v for k, v in (design.get("units") or {}).items() if k != "observation"}
    counts: dict[str, dict[str, dict[str, int]]] = {}
    for fname, fac in (design.get("factors") or {}).items():
        col = fac["column"]
        per: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
        for i, r in enumerate(rows):
            if col not in r:
                continue
            for ucol in units.values():
                per[r[col]][ucol].add(r[ucol] if ucol in r else str(i))
        counts[fname] = {lvl: {u: len(k) for u, k in d.items()} for lvl, d in per.items()}
        for lvl in fac.get("levels", []):
            counts[fname].setdefault(lvl, {u: 0 for u in units.values()})

    names = [r.get("sample", "") for r in rows]
    has_r1 = "fastq_1" in columns
    paired = [bool((r.get("fastq_2") or "").strip()) for r in rows] if has_r1 else []
    layout = "none"
    if has_r1 and rows:
        layout = "paired" if all(paired) else "single" if not any(paired) else "mixed"
    fastq = {
        c: [(r.get(c) or "").strip() for r in rows[:500]]
        for c in ("fastq_1", "fastq_2")
        if c in columns
    }
    own: dict[str, list[str]] = defaultdict(list)
    for r in rows:
        word = (r.get("strandedness") or "").strip()
        if word:
            own[word].append(r.get("sample", ""))
    strandedness = {w: {"n": len(who), "samples": who[:20]} for w, who in sorted(own.items())}
    out = {
        "extractor": "bulk.sample_table@3",
        "type": "sample_table",
        "n_obs": len(rows),
        "fields": {"columns": fields, "fastq": fastq, "strandedness": strandedness},
        "counts_per_group": counts,
        "domain": {
            "n_samples": len(rows),
            "has_sample_column": "sample" in columns,
            "layout": layout,
            "n_duplicate_samples": len(names) - len(set(names)),
            "n_empty_sample_names": sum(1 for n in names if not n.strip()),
            "n_samples_own_strandedness": sum(len(who) for who in own.values()),
        },
    }
    json.dump(out, sys.stdout, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

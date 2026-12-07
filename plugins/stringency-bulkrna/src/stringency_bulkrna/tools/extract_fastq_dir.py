#!/usr/bin/env python3
"""State extractor for object type `fastq_dir`: the directory holding a study's FASTQ files,
which the sample table names by file name. Standard library only.

usage: extract_fastq_dir.py <directory> <design.json>
Prints the envelope: n_obs (FASTQ files), fields.files (their names, the first 500),
fields.read_names (for each of those files, how many reads were read and whether their names
carry a UMI), and domain: the count, the total size, the files that are not gzip-compressed, and
how many files have a UMI in the read names, have none, or could not be told.

Only the names of the first reads of each file are read, so that the check of a study's
declarations can say what its files look like before a project exists. No sequence is kept,
and a file is not validated here: the method's first step, `inspect-reads`, checks every record
it reads and applies the same UMI rule (the method's test keeps the two in agreement).
"""

from __future__ import annotations

import gzip
import json
import os
import re
import sys
from collections import Counter

SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
MAX_FILES = 500

# The rule `inspect-reads` applies (stringency-rnaseq, modules/inspect-reads): a UMI in the read
# name is bases after an underscore at the end of the first word of the name; a file carries
# UMIs when at least 90% of the names read end so and no one ending is on more than 50% of them
# (an ending every read shares is a sample index, or N where no UMI was read). A file with
# fewer than 1,000 reads is not asked. Starting values, not measured on a set of deliveries.
N_READS = 20000
MIN_READS = 1000
MIN_PCT_UMI = 90.0
MAX_PCT_SAME_UMI = 50.0
UMI = re.compile(r"^@\S*_([ACGTN]{6,})(\s|/|$)")


def first_names(path: str, n_reads: int) -> list[str] | None:
    """The name lines of the first `n_reads` records, or None when the file cannot be read as
    FASTQ (it does not open or decompress, or a name line does not start with @)."""
    opener = gzip.open if path.endswith(".gz") else open
    names: list[str] = []
    try:
        with opener(path, "rt", encoding="ascii", errors="replace") as f:
            for i, line in enumerate(f):
                if i >= 4 * n_reads:
                    break
                if i % 4 == 0:
                    if not line.strip():
                        break  # a blank line after the last record, as `inspect-reads` allows
                    if not line.startswith("@"):
                        return None
                    names.append(line.rstrip("\n"))
    except (OSError, EOFError, ValueError):
        return None
    return names


def umi_in_names(names: list[str]) -> bool | None:
    """Whether the read names carry a UMI; None when there are too few reads to tell."""
    if len(names) < MIN_READS:
        return None
    found = [m.group(1) for m in map(UMI.match, names) if m]
    if 100.0 * len(found) < MIN_PCT_UMI * len(names):
        return False
    commonest = Counter(found).most_common(1)[0][1]
    return 100.0 * commonest <= MAX_PCT_SAME_UMI * len(found)


def main(argv: list[str]) -> int:
    root = argv[1]
    files: list[tuple[str, int]] = []
    for base, _dirs, names in os.walk(root, followlinks=True):
        for name in names:
            if name.endswith(SUFFIXES):
                full = os.path.join(base, name)
                files.append((os.path.relpath(full, root), os.path.getsize(full)))
    files.sort()
    read_names: dict[str, dict[str, int | bool | None]] = {}
    for rel, _size in files[:MAX_FILES]:
        seen = first_names(os.path.join(root, rel), N_READS)
        umi = umi_in_names(seen) if seen is not None else None
        read_names[rel] = {"reads": len(seen) if seen is not None else 0, "umi": umi}
    told = [v["umi"] for v in read_names.values()]
    out = {
        "extractor": "bulk.fastq_dir@2",
        "type": "fastq_dir",
        "n_obs": len(files),
        "fields": {"files": [f for f, _ in files[:MAX_FILES]], "read_names": read_names},
        "counts_per_group": {},
        "domain": {
            "n_fastq": len(files),
            "total_gb": round(sum(s for _, s in files) / 1e9, 3),
            "n_not_gzipped": sum(1 for f, _ in files if not f.endswith(".gz")),
            "n_umi_in_read_names": sum(1 for u in told if u is True),
            "n_no_umi_in_read_names": sum(1 for u in told if u is False),
            "n_read_names_not_told": sum(1 for u in told if u is None),
            "reads_examined_per_file": N_READS,
        },
    }
    json.dump(out, sys.stdout, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

#!/usr/bin/env python3
"""State extractor for object type `fastq_dir`: the directory holding a study's FASTQ files,
which the sample table names by file name. Standard library only; reads no sequence.

usage: extract_fastq_dir.py <directory> <design.json>
Prints the envelope: n_obs (FASTQ files), fields.files (their names, the first 500), and
domain: the count, the total size, the count of files that are not gzip-compressed.
"""

from __future__ import annotations

import json
import os
import sys

SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def main(argv: list[str]) -> int:
    root = argv[1]
    files: list[tuple[str, int]] = []
    for base, _dirs, names in os.walk(root, followlinks=True):
        for name in names:
            if name.endswith(SUFFIXES):
                full = os.path.join(base, name)
                files.append((os.path.relpath(full, root), os.path.getsize(full)))
    files.sort()
    out = {
        "extractor": "bulk.fastq_dir@1",
        "type": "fastq_dir",
        "n_obs": len(files),
        "fields": {"files": [f for f, _ in files[:500]]},
        "counts_per_group": {},
        "domain": {
            "n_fastq": len(files),
            "total_gb": round(sum(s for _, s in files) / 1e9, 3),
            "n_not_gzipped": sum(1 for f, _ in files if not f.endswith(".gz")),
        },
    }
    json.dump(out, sys.stdout, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

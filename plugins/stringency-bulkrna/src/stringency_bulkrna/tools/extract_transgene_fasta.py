#!/usr/bin/env python3
"""State extractor for object type `transgene_fasta`: a FASTA file, gzip accepted. Standard library
only. Reads the first sequence name always, and every sequence name when the file is small
(under 50 MB), so a construct or spike-in file is listed whole and a genome is not scanned.

usage: extract_transgene_fasta.py <file.fa[.gz]> <design.json>
Prints the envelope: n_obs (sequences counted, 0 when not scanned), fields.sequences (names,
the first 200), and domain: size, whether it is gzip-compressed, the first sequence's name.
"""

from __future__ import annotations

import gzip
import json
import os
import sys

SMALL = 50_000_000


def main(argv: list[str]) -> int:
    path = argv[1]
    size = os.path.getsize(path)
    gz = path.endswith(".gz")
    opener = gzip.open if gz else open
    names: list[str] = []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
                if size >= SMALL:
                    break
    scanned = size < SMALL
    out = {
        "extractor": "bulk.transgene_fasta@1",
        "type": "transgene_fasta",
        "n_obs": len(names) if scanned else 0,
        "fields": {"sequences": names[:200]},
        "counts_per_group": {},
        "domain": {
            "size_gb": round(size / 1e9, 3),
            "gzipped": gz,
            "first_sequence": names[0] if names else "",
            "all_sequences_listed": scanned,
        },
    }
    json.dump(out, sys.stdout, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

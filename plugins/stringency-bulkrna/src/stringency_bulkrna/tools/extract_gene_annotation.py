#!/usr/bin/env python3
"""State extractor for object type `gene_annotation`: a GTF file, gzip accepted. Standard
library only. Reads the header comments and the first 5,000 feature lines, which is enough to
say which dialect the file is written in.

usage: extract_gene_annotation.py <file.gtf[.gz]> <design.json>
Prints the envelope with domain: `flavor` (ensembl: `gene_biotype` attributes; gencode:
`gene_type`; other: neither, as NCBI RefSeq), the genome build and version the header names,
the first sequence name, and whether the lines carry `gene_name`.
"""

from __future__ import annotations

import gzip
import json
import os
import sys

LINES = 5000


def main(argv: list[str]) -> int:
    path = argv[1]
    opener = gzip.open if path.endswith(".gz") else open
    header: dict[str, str] = {}
    first_seq = ""
    seen = {"gene_biotype": False, "gene_type": False, "gene_name": False}
    n = 0
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                parts = line.lstrip("#!").strip().split(None, 1)
                if len(parts) == 2:
                    header[parts[0].rstrip(":")] = parts[1]
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            first_seq = first_seq or cols[0]
            for key, found in seen.items():
                seen[key] = found or f"{key} " in cols[8]
            n += 1
            if n >= LINES:
                break
    flavor = "ensembl" if seen["gene_biotype"] else "gencode" if seen["gene_type"] else "other"
    out = {
        "extractor": "bulk.gene_annotation@1",
        "type": "gene_annotation",
        "n_obs": 0,
        "fields": {"header": header},
        "counts_per_group": {},
        "domain": {
            "flavor": flavor,
            "has_gene_name": seen["gene_name"],
            "genome_build": header.get("genome-build", ""),
            "genome_version": header.get("genome-version", ""),
            "first_sequence": first_seq,
            "size_gb": round(os.path.getsize(path) / 1e9, 3),
        },
    }
    json.dump(out, sys.stdout, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

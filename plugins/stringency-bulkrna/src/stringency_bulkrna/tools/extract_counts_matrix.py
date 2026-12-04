#!/usr/bin/env python3
"""State extractor for object type `counts_matrix`: a TSV (or CSV) of genes by samples, the
gene identifier in the first column, optional annotation columns (`gene_name`, `gene_biotype`)
and one numeric column per sample. Standard library only; reads the file once.

usage: extract_counts_matrix.py <counts.tsv> <design.json>
Prints the envelope: n_obs (genes), fields.samples and fields.annotation_columns (no
`fields.columns`: a design column is not a matrix column, and init must not look for one here),
and domain: n_samples, the sample names as text, the smallest, median and largest library size.
"""

from __future__ import annotations

import csv
import json
import sys

ANNOTATION = {"gene_id", "gene_name", "gene_biotype", "gene", "symbol"}


def main(argv: list[str]) -> int:
    path = argv[1]
    delim = "," if path.endswith(".csv") else "\t"
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter=delim)
        header = next(reader)
        keep = [i for i, c in enumerate(header) if i > 0 and c.lower() not in ANNOTATION]
        totals = [0.0] * len(keep)
        n = 0
        for row in reader:
            n += 1
            for j, i in enumerate(keep):
                try:
                    totals[j] += float(row[i])
                except (ValueError, IndexError):
                    pass
    samples = [header[i] for i in keep]
    ordered = sorted(totals)
    out = {
        "extractor": "bulk.counts_matrix@1",
        "type": "counts_matrix",
        "n_obs": n,
        "n_var": len(samples),
        "fields": {
            "samples": samples,
            "annotation_columns": [c for i, c in enumerate(header) if i not in keep],
        },
        "counts_per_group": {},
        "domain": {
            "n_samples": len(samples),
            "samples": ";".join(samples),
            "library_size_min": ordered[0] if ordered else 0,
            "library_size_median": ordered[len(ordered) // 2] if ordered else 0,
            "library_size_max": ordered[-1] if ordered else 0,
        },
    }
    json.dump(out, sys.stdout, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

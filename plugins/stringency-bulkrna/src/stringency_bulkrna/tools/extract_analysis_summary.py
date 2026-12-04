#!/usr/bin/env python3
"""State extractor for object type `analysis_summary`: a JSON object of named facts a module
writes about what it computed (samples failing QC, the smallest group, a dispersion fallback),
carried into the state envelope's `domain` block so predicates read them without the data.
Standard library only.

usage: extract_analysis_summary.py <summary.json> <design.json>
Numbers, text and booleans are kept; nested values are dropped, so a module writes a list as
text (`;`-separated) beside its count.
"""

from __future__ import annotations

import json
import sys


def main(argv: list[str]) -> int:
    with open(argv[1]) as f:
        doc = json.load(f)
    if not isinstance(doc, dict):
        print("analysis_summary must be a JSON object", file=sys.stderr)
        return 2
    domain = {k: v for k, v in doc.items() if isinstance(v, (int, float, str, bool))}
    env = {
        "extractor": "bulk.analysis_summary@1",
        "type": "analysis_summary",
        "n_obs": int(doc.get("n_samples", 0) or 0),
        "n_var": int(doc.get("n_genes", 0) or 0),
        "fields": {k: type(v).__name__ for k, v in doc.items()},
        "counts_per_group": {},
        "domain": domain,
    }
    print(json.dumps(env, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

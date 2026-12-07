#!/usr/bin/env python3

import gzip
import os
from collections import defaultdict
from pathlib import Path

import pandas as pd

PROJECT = Path(os.environ["PROJECT"]).resolve()
ALIGN = Path(os.environ.get(
    "ALIGN_DIR", PROJECT / "results/analysis/18_align"))

WINDOW = 100_000

rows = []

for paf in sorted(ALIGN.glob("*.paf.gz")):
    arm = paf.name.split(".")[0]
    cover = defaultdict(lambda: {"+": 0, "-": 0})

    with gzip.open(paf, "rt") as f:
        for line in f:
            x = line.split("\t", 6)
            cover[x[0]][x[4]] += int(x[3]) - int(x[2])

    # Overlapping alignments can add up past the window.
    for window, c in cover.items():
        rows.append((
            arm,
            min(c["+"], WINDOW) / WINDOW,
            min(c["-"], WINDOW) / WINDOW,
            c["-"] > 0,
        ))

d = pd.DataFrame(rows, columns=["arm", "plus", "minus", "has_minus"])

summary = (
    d.groupby("arm")
    .agg(
        windows=("plus", "size"),
        plus_cover=("plus", "mean"),
        minus_cover=("minus", "mean"),
        with_minus=("has_minus", "mean"),
    )
    .round(3)
    .sort_values("plus_cover")
)

print(f"Alignments: {ALIGN}")
print(summary.to_string())

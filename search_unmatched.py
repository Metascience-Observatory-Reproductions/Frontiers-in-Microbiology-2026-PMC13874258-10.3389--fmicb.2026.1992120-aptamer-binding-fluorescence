"""Search every column group of Table S1 for NumPy normal noise, whatever curve lies under it.

Within one BioRep the three technical-replicate columns share the concentration, so if each cell
is curve(C) + s * z, the differences between columns (Tech 1 - Tech 2, Tech 1 - Tech 3) are
s * (difference of draws) and the curve drops out. For every seed 0-100,000 of NumPy's legacy
RandomState and every start draw 0-366, this fits s by least squares and reports a group when
every difference is matched to within 0.02 (two-decimal rounding moves a difference by at most
0.01). Both fill orders are tried: column by column (Tech 1 rows 6-16, then Tech 2, then Tech 3)
and row by row. Prints the matches per group; groups with none are listed as such.
Runs in about a minute.
"""

import csv
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table_s1_raw_data.csv", encoding="utf-8")))
cols = list(rows[0])[2:]
groups = {}
for c in cols:
    groups.setdefault(c.rsplit(" Tech", 1)[0], []).append(np.array([float(r[c]) for r in rows]))

SEEDS, STARTS, TOL = range(0, 100001), 367, 0.02
found = {g: [] for g in groups}
for seed in SEEDS:
    z = np.random.RandomState(seed).standard_normal(STARTS + 33)
    win = sliding_window_view(z, 33)[:STARTS]           # (start, 33)
    orders = {"column by column": win.reshape(STARTS, 3, 11),
              "row by row": win.reshape(STARTS, 11, 3).transpose(0, 2, 1)}
    for g, (a, b, c) in groups.items():
        d = np.concatenate([a - b, a - c])
        for order, w in orders.items():
            e = np.concatenate([w[:, 0] - w[:, 1], w[:, 0] - w[:, 2]], axis=1)   # (start, 22)
            s = (e @ d) / (e * e).sum(axis=1)
            res = np.abs(d[None, :] - s[:, None] * e).max(axis=1)
            for k in np.where((res < TOL) & (np.abs(s) > 0.05))[0]:
                found[g].append(f"seed {seed}, draws {k}-{k + 32}, {order}, s = {s[k]:.4f}, "
                                f"largest miss {res[k]:.2g}")

for g, hits in found.items():
    print(f"{g}: " + ("; ".join(hits) if hits else "no seed 0-100,000, start 0-366 matches"))

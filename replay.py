"""Regenerate the Supplementary Table S1 cells that equal NumPy random draws, and compare.

Supplementary Table S1 (Table_1.xlsx, sheet Raw_Data_Supplementary) of Manfredini et al. 2026,
Frontiers in Microbiology 17:1992120. `table_s1_raw_data.csv` is a transcription of that sheet.

Four groups of 33 cells (three technical-replicate columns x 11 concentrations, filled column
by column) are regenerated with NumPy's legacy RandomState (np.random.seed + np.random.normal):

  Bipesco2 SPECIFIC BioRep 1 (B6:D16)  100*C^1.2/(50^1.2 + C^1.2) + normal(0, 3)   seed 42, draws 0-32
  Bipesco2 SPECIFIC BioRep 2 (E6:G16)  100*C^1.2/(40^1.2 + C^1.2) + normal(0, 3)   seed 10, draws 0-32
  Bip_S ASPECIFIC  BioRep 2 (N6:P16)  normal(8, 3)                                 seed 20, draws 0-32
  Bip_S ASPECIFIC  BioRep 3 (Q6:S16)  round(normal(4.5, 1.5), 2)                   seed 42, draws 165-197

A full-precision cell is reproduced when the published value equals the generated double written
to 15 significant digits (the precision a spreadsheet stores), either rounded or cut off after the
15th digit. A two-decimal cell is reproduced when it equals the generated value rounded to two
decimals. Writes compare.csv and exits 1 unless every cell is reproduced.
"""

import csv
import sys
from decimal import ROUND_DOWN, ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CONC = [0, 2.5, 5, 10, 20, 40, 80, 120, 160, 200, 250]   # nM, sheet rows 6-16
LETTERS = "BCDEFGHIJKLMNOPQRS"


def hill(c, bmax, kd, h):
    return bmax * c ** h / (kd ** h + c ** h)


def to_15_digits(x, rounding):
    d = Decimal(repr(float(x)))
    if d == 0:
        return 0.0
    return float(d.quantize(Decimal(1).scaleb(d.adjusted() - 14), rounding=rounding))


# --- regenerate ------------------------------------------------------------------------
GROUPS = []   # (name, first column letter, seed, first draw, generated values in sheet order, decimals)

np.random.seed(42)
noise = np.random.normal(0, 3, 33)                         # seed 42, draws 0-32
values = [hill(CONC[i % 11], 100, 50, 1.2) + noise[i] for i in range(33)]
GROUPS.append(("Bipesco2 SPECIFIC BioRep 1", "B", 42, 0, values, None))
np.random.normal(0, 1, 132)                                # seed 42, draws 33-164: not found in the sheet
values = np.random.normal(4.5, 1.5, 33)                    # seed 42, draws 165-197
GROUPS.append(("Bip_S ASPECIFIC BioRep 3", "Q", 42, 165, list(values), 2))

np.random.seed(10)
noise = np.random.normal(0, 3, 33)                         # seed 10, draws 0-32
values = [hill(CONC[i % 11], 100, 40, 1.2) + noise[i] for i in range(33)]
GROUPS.append(("Bipesco2 SPECIFIC BioRep 2", "E", 10, 0, values, None))

np.random.seed(20)
values = np.random.normal(8, 3, 33)                        # seed 20, draws 0-32
GROUPS.append(("Bip_S ASPECIFIC BioRep 2", "N", 20, 0, list(values), None))

# --- compare ---------------------------------------------------------------------------
rows = list(csv.DictReader(open(HERE / "table_s1_raw_data.csv", encoding="utf-8")))
header = list(rows[0])
out, total, ok_total = [], 0, 0
for name, first, seed, draw0, gen, decimals in GROUPS:
    ok = 0
    for i, g in enumerate(gen):
        letter = LETTERS[LETTERS.index(first) + i // 11]
        r = rows[i % 11]
        col = header[2 + LETTERS.index(letter)]
        pub_text = r[col]
        pub = float(pub_text)
        g = float(g)
        if decimals is None:
            if pub == to_15_digits(g, ROUND_HALF_UP):
                stored = "15 digits, rounded"
            elif pub == to_15_digits(g, ROUND_DOWN):
                stored = "15 digits, cut"
            else:
                stored = ""
        else:
            stored = "2 decimals" if pub == float(Decimal(repr(g)).quantize(Decimal("0.01"), ROUND_HALF_UP)) else ""
        ok += stored != ""
        d = pub - g
        out.append({"sheet_cell": f"{letter}{r['sheet_row']}", "concentration_nM": r["Aptamer_Concentration (nM)"],
                    "column": col, "seed": seed, "draw": draw0 + i, "published": pub_text,
                    "generated": repr(g), "diff": "0" if d == 0 else f"{d:.2e}", "stored_as": stored})
    print(f"{name} ({first}-{LETTERS[LETTERS.index(first) + 2]}, seed {seed}, draws {draw0}-{draw0 + 32}): "
          f"{ok} of {len(gen)} cells reproduced")
    total += len(gen)
    ok_total += ok

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"\n{ok_total} of {total} cells of Supplementary Table S1 reproduced.")
sys.exit(0 if ok_total == total else 1)

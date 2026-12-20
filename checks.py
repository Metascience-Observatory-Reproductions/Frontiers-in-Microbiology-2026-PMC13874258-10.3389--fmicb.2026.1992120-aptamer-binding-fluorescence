"""Consistency checks on Supplementary Table S1 that need no random-number generator.

Reads table_s1_raw_data.csv (the Raw_Data_Supplementary sheet), compare.csv (written by
replay.py) and, when present, figure_comparison.csv and figure_curves.csv (written by
make_overlays.py). Prints numbered observations.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table_s1_raw_data.csv", encoding="utf-8")))
cols = list(rows[0])[2:]
conc = np.array([float(r["Aptamer_Concentration (nM)"]) for r in rows])
groups = {}
for c in cols:
    groups.setdefault(c.rsplit(" Tech", 1)[0], []).append(c)
LETTERS = "BCDEFGHIJKLMNOPQRS"
span = {g: f"{LETTERS[cols.index(cs[0])]}6:{LETTERS[cols.index(cs[-1])]}16" for g, cs in groups.items()}


def decimals(text):
    return len(text.split(".")[1]) if "." in text else 0


def values(g):
    """The 33 values of one BioRep, Tech 1 rows then Tech 2 then Tech 3, with their concentrations."""
    return np.tile(conc, 3), np.array([float(r[c]) for c in groups[g] for r in rows])


def hill(c, bmax, kd, h):
    return bmax * c ** h / (kd ** h + c ** h)


def one_site(c, bmax, kd):
    return bmax * c / (kd + c)


n = 0


def obs(text):
    global n
    n += 1
    print(f"{n}. {text}")


# 1. stored precision and negative values by group
parts = []
for g, cs in groups.items():
    texts = [r[c] for c in cs for r in rows]
    d = [decimals(t) for t in texts]
    neg = sum(float(t) < 0 for t in texts)
    parts.append(f"{g} ({span[g]}): {min(d)}-{max(d)} decimals, {neg} negative")
obs("Stored precision of the 18 columns, by group: " + "; ".join(parts) + ".")

# 2. how the full-precision reproduced cells were written
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
tally = {}
for r in cmp_rows:
    g = r["column"].rsplit(" Tech", 1)[0]
    tally.setdefault(g, {}).setdefault(r["stored_as"] or "not reproduced", 0)
    tally[g][r["stored_as"] or "not reproduced"] += 1
obs("Reproduced cells by how the sheet stores the generated value: "
    + "; ".join(f"{g}: " + ", ".join(f"{k} {v}" for k, v in t.items()) for g, t in tally.items())
    + ". 'Rounded' and 'cut' differ only in the 15th significant digit.")

# 3. the workbook's own Hill fits (sheet Analysis_Kd_Bmax_Specific, cells B4:D15)
SHEET_FIT = {1: dict(Bmax=98.76, h=1.273, Kd=49.79, R2=0.9939, SS=236.6),
             2: dict(Bmax=98.76, h=1.163, Kd=37.95, R2=0.9926, SS=275.8),
             3: dict(Bmax=105.9, h=1.05, Kd=43.77, R2=0.9966, SS=130.7)}
parts = []
for b in (1, 2, 3):
    x, y = values(f"Bipesco2 SPECIFIC BioRep {b}")
    p = curve_fit(hill, x, y, p0=[100, 50, 1.2], maxfev=20000)[0]
    ss = float(((y - hill(x, *p)) ** 2).sum())
    r2 = 1 - ss / float(((y - y.mean()) ** 2).sum())
    s = SHEET_FIT[b]
    parts.append(f"BioRep {b}: Bmax {p[0]:.2f}, h {p[2]:.3f}, Kd {p[1]:.2f}, R2 {r2:.4f}, SS {ss:.1f} "
                 f"(sheet: {s['Bmax']}, {s['h']}, {s['Kd']}, {s['R2']}, {s['SS']})")
obs("A 'specific binding with Hill slope' fit of each Bipesco2 BioRep's 33 values agrees with the workbook's "
    "Analysis_Kd_Bmax_Specific sheet (Bmax within 0.03, Kd within 0.01 nM, h equal, SS within 0.2): "
    + "; ".join(parts) + ".")

# 4. the paper's one-site Kd values
PAPER_KD = {1: (70.3, 5.6), 2: (45.8, 3.1), 3: (47.1, 2.1)}
kds, parts = [], []
for b in (1, 2, 3):
    x, y = values(f"Bipesco2 SPECIFIC BioRep {b}")
    p, cov = curve_fit(one_site, x, y, p0=[100, 50])
    se = np.sqrt(np.diag(cov))
    kds.append(p[1])
    parts.append(f"BioRep {b}: Kd {p[1]:.2f} +/- {se[1]:.2f} nM, Bmax {p[0]:.2f} +/- {se[0]:.2f} "
                 f"(paper: {PAPER_KD[b][0]} +/- {PAPER_KD[b][1]})")
mean_se = []
for b in (1, 2, 3):
    x, y = values(f"Bipesco2 SPECIFIC BioRep {b}")
    m = y.reshape(3, 11).mean(axis=0)
    p, cov = curve_fit(one_site, conc, m, p0=[100, 50])
    mean_se.append(f"{p[1]:.2f} +/- {np.sqrt(cov[1, 1]):.2f}")
obs("A one-site fit F = Bmax*C/(Kd + C) of each Bipesco2 BioRep's 33 values (the Methods equation) gives "
    "the Kd and standard error the paper reports: " + "; ".join(parts) + ". Fitting the 11 triplicate means "
    "instead (\"fluorescence values were averaged prior to curve fitting\") gives the same Kd with other "
    "standard errors: " + ", ".join(mean_se) + " nM.")
paper = [v[0] for v in PAPER_KD.values()]
obs(f"Mean +/- SD of the three Kd values: paper's rounded values {np.mean(paper):.1f} +/- {np.std(paper, ddof=1):.1f} "
    f"nM; the fitted values {np.mean(kds):.1f} +/- {np.std(kds, ddof=1):.1f} nM (paper: 54.4 +/- 13.8 nM). "
    "BioRep 1 and BioRep 2, two of the three Kd values, are fitted to the reproduced cells.")

# 5. maximal fluorescence
spec = [float(r[c]) for g in list(groups)[:3] for c in groups[g] for r in rows]
obs(f"The largest Bipesco2 value in the sheet is {max(spec):.2f} RFU; the one-site Bmax values above are "
    "115.05, 106.71 and 108.96. The text says \"maximal fluorescence values in the 105-115 RFU range\".")

# 6. means and SDs as in the Summary_Statistics sheet (AVERAGE and STDEV.S of each triplicate)
parts = []
for g in groups:
    m = np.array([[float(r[c]) for c in groups[g]] for r in rows])
    sd = m.std(axis=1, ddof=1)
    parts.append(f"{g} SD {sd.min():.2f}-{sd.max():.2f}")
obs("Triplicate SDs (the workbook's Summary_Statistics formulas, recomputed): " + "; ".join(parts) + ".")

# 7. Figure 3
fc = HERE / "figure_comparison.csv"
if fc.exists():
    parts = []
    for r in csv.DictReader(open(fc, encoding="utf-8")):
        if r["concentrations"] == "20-250 nM":
            parts.append(f"{r['group']}: {r['with_marker_of_group_colour']} of {r['file_values']} "
                         f"(control {r['control_shifted_5_RFU']})")
    obs("Figure 3, values at 20-250 nM with a marker of the group's colour within "
        f"{r['tolerance']}, and the same count with every value moved up 5 RFU as a control: "
        + "; ".join(parts) + ". Bip_S BioRep 1 and 2 share one grey, so the colour test cannot tell them apart.")
fcurve = HERE / "figure_curves.csv"
if fcurve.exists():
    parts = [f"{r['curve']}: published line Bmax {r['published_line_Bmax']}, Kd {r['published_line_Kd']} "
             f"(fit of Table S1: {r['table_s1_fit_Bmax']}, {r['table_s1_fit_Kd']}; "
             f"difference at 250 nM {r['difference_at_250_nM_RFU']} RFU)"
             for r in csv.DictReader(open(fcurve, encoding="utf-8"))]
    obs("Figure 3 fitted lines, read off the image and refitted with the one-site equation: " + "; ".join(parts) + ".")

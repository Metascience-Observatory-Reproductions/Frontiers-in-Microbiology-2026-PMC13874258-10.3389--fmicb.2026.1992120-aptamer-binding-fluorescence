"""Draw the Supplementary Table S1 values on the published Figure 3 and count the agreement.

Reads the Figure 3 image embedded in the article PDF (sources/10.3389--fmicb.2026.1992120.pdf,
page 8, the 3036 x 2057 pixel image), table_s1_raw_data.csv and compare.csv. Writes
overlays/figure_3_overlay.png and figure_comparison.csv.

Figure 3 is a raster scatter plot: every technical-replicate value of the sheet is plotted at its
concentration, BioRep 1 red, BioRep 2 blue, BioRep 3 green, Bip_S grey. A sheet value counts as
plotted when the published image has a pixel of that group's colour within RADIUS_PX of the
value's position. The same count with every value moved up by 5 RFU is the control.
"""

import csv
from pathlib import Path

import fitz  # PyMuPDF
import matplotlib
import numpy as np
from scipy.optimize import curve_fit

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3389--fmicb.2026.1992120.pdf"

# Axis calibration, measured on the 3036 x 2057 image from the figure's own tick marks (centre of
# each 4-pixel-wide major tick line):
X0_PX, X0_VAL = 308.5, 0.0       # x tick labelled 0 (nM)
X1_PX, X1_VAL = 2941.5, 250.0    # x tick labelled 250 (nM)
Y0_PX, Y0_VAL = 1672.5, 0.0      # y tick labelled 0 (RFU)
Y1_PX, Y1_VAL = 362.5, 80.0      # y tick labelled 80 (RFU)
RADIUS_PX = 14                   # = 0.86 RFU vertically, 1.33 nM horizontally
CONTROL_SHIFT = 5.0              # RFU

# Marker colours of the published figure (RGB) by sheet column group
COLOURS = {"Bipesco2 SPECIFIC BioRep 1": (254, 0, 0), "Bipesco2 SPECIFIC BioRep 2": (0, 0, 254),
           "Bipesco2 SPECIFIC BioRep 3": (0, 210, 139), "Bip_S ASPECIFIC BioRep 1": (128, 128, 128),
           "Bip_S ASPECIFIC BioRep 2": (128, 128, 128), "Bip_S ASPECIFIC BioRep 3": (192, 192, 192)}


def x_px(v):
    return X0_PX + (v - X0_VAL) * (X1_PX - X0_PX) / (X1_VAL - X0_VAL)


def y_px(v):
    return Y0_PX + (v - Y0_VAL) * (Y1_PX - Y0_PX) / (Y1_VAL - Y0_VAL)


def load_figure():
    doc = fitz.open(PDF)
    for img in doc[7].get_images():
        if (img[2], img[3]) == (3036, 2057):
            pix = fitz.Pixmap(doc, img[0])
            if pix.n != 3:
                pix = fitz.Pixmap(fitz.csRGB, pix)
            return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, 3)
    raise SystemExit("Figure 3 image not found on page 8 of the PDF")


def colour_near(img, x, y, rgb, tol=25):
    xi, yi = int(round(x)), int(round(y))
    win = img[max(0, yi - RADIUS_PX):yi + RADIUS_PX + 1, max(0, xi - RADIUS_PX):xi + RADIUS_PX + 1].astype(int)
    yy, xx = np.mgrid[max(0, yi - RADIUS_PX):yi + RADIUS_PX + 1, max(0, xi - RADIUS_PX):xi + RADIUS_PX + 1]
    inside = (xx - x) ** 2 + (yy - y) ** 2 <= RADIUS_PX ** 2
    hit = (np.abs(win - np.array(rgb)).max(axis=2) <= tol) & inside
    return bool(hit.any())


def trace_curve(img, rgb):
    """One-site curve F = Bmax*C/(Kd + C) fitted to the published fitted line of one colour.

    Reads the thin line's centre in every image column at 2.5 nM steps from 25 to 247.5 nM,
    skips columns where a marker of that colour sits (run taller than 6 px), then drops points
    more than 0.3 RFU off the fit and refits, five times.
    """
    cs, vs = [], []
    for c in np.arange(25, 250, 2.5):
        ys = np.where(np.abs(img[:, int(round(x_px(c)))].astype(int) - np.array(rgb)).max(axis=1) <= 60)[0]
        if len(ys) == 0 or ys.max() - ys.min() > 6:
            continue
        cs.append(c)
        vs.append(Y0_VAL + (ys.mean() - Y0_PX) * (Y1_VAL - Y0_VAL) / (Y1_PX - Y0_PX))
    cs, vs = np.array(cs), np.array(vs)
    keep = np.ones(len(cs), bool)
    for _ in range(5):
        p = curve_fit(lambda x, bmax, kd: bmax * x / (kd + x), cs[keep], vs[keep], p0=[100, 50])[0]
        keep = np.abs(vs - p[0] * cs / (p[1] + cs)) < 0.3
    return p, int(keep.sum()), len(cs)


def main():
    img = load_figure()
    rows = list(csv.DictReader(open(HERE / "table_s1_raw_data.csv", encoding="utf-8")))
    cols = list(rows[0])[2:]
    reproduced = {(r["column"], r["sheet_cell"][1:]) for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))
                  if r["stored_as"]}
    points = []   # (conc, value, group, reproduced)
    for r in rows:
        for c in cols:
            group = c.rsplit(" Tech", 1)[0]
            points.append((float(r["Aptamer_Concentration (nM)"]), float(r[c]), group, (c, r["sheet_row"]) in reproduced))

    summary = {}
    for conc, v, group, rep in points:
        for subset in ("all concentrations", "20-250 nM"):
            if subset == "20-250 nM" and conc < 20:
                continue
            s = summary.setdefault((group, subset), [0, 0, 0, 0])
            s[0] += 1
            s[1] += rep
            s[2] += colour_near(img, x_px(conc), y_px(v), COLOURS[group])
            s[3] += colour_near(img, x_px(conc), y_px(v + CONTROL_SHIFT), COLOURS[group])
    tol = (f"{RADIUS_PX} px = {RADIUS_PX / abs(Y1_PX - Y0_PX) * 80:.2f} RFU / "
           f"{RADIUS_PX / (X1_PX - X0_PX) * 250:.2f} nM")
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["panel", "group", "concentrations", "file_values", "reproduced_cells",
                    "with_marker_of_group_colour", "control_shifted_5_RFU", "tolerance"])
        for (g, subset), (n, rep, hit, ctl) in summary.items():
            w.writerow(["Figure 3", g, subset, n, rep, hit, ctl, tol])
    n_all = len(points)
    n_hit = sum(v[2] for k, v in summary.items() if k[1] == "all concentrations")
    n_rep = sum(p[3] for p in points)
    hi = [v for k, v in summary.items() if k[1] == "20-250 nM"]
    n_hi, n_hi_hit, n_hi_ctl = sum(v[0] for v in hi), sum(v[2] for v in hi), sum(v[3] for v in hi)

    # one-site fits F = Bmax*C/(Kd + C) of each Bipesco2 BioRep (all 33 values), as in the paper
    fits = {}
    for b in (1, 2, 3):
        g = f"Bipesco2 SPECIFIC BioRep {b}"
        c = np.array([p[0] for p in points if p[2] == g])
        y = np.array([p[1] for p in points if p[2] == g])
        fits[b] = curve_fit(lambda x, bmax, kd: bmax * x / (kd + x), c, y, p0=[100, 50])[0]

    with open(HERE / "figure_curves.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["curve", "published_line_Bmax", "published_line_Kd", "line_points_used", "line_points_read",
                    "table_s1_fit_Bmax", "table_s1_fit_Kd", "difference_at_250_nM_RFU"])
        for b in (1, 2, 3):
            (pb, pk), used, read = trace_curve(img, COLOURS[f"Bipesco2 SPECIFIC BioRep {b}"])
            fb, fk = fits[b]
            w.writerow([f"Bipesco2 BioRep {b}", f"{pb:.2f}", f"{pk:.2f}", used, read, f"{fb:.2f}", f"{fk:.2f}",
                        f"{pb * 250 / (pk + 250) - fb * 250 / (fk + 250):.2f}"])

    # --- the overlay: crop to the plot with its axes and legend ---------------------------------
    crop = img[0:2057, 0:3036]
    fig, axes = plt.subplots(1, 2, figsize=(20, 7.2), dpi=110)
    for ax in axes:
        ax.imshow(crop, interpolation="lanczos")
        ax.set_axis_off()
    axes[0].set_title("Figure 3 as published", fontsize=13)
    halo = [pe.withStroke(linewidth=2.6, foreground="white")]
    for conc, v, group, rep in points:
        axes[1].plot(x_px(conc), y_px(v), marker="x", ms=6, mew=1.4, color="red" if rep else "blue",
                     path_effects=halo, zorder=3)
    cc = np.linspace(0, 250, 500)
    for b, (bmax, kd) in fits.items():
        axes[1].plot(x_px(cc), y_px(bmax * cc / (kd + cc)), "k--", lw=0.9, zorder=2)
    axes[1].plot([], [], "k--", lw=0.9, label="one-site fit of each Bipesco2 BioRep's Table S1 values "
                 f"(Kd {fits[1][1]:.1f}, {fits[2][1]:.1f}, {fits[3][1]:.1f} nM)")
    axes[1].plot([], [], "x", color="red", mew=1.4, label=f"Table S1 cell reproduced by NumPy ({n_rep})")
    axes[1].plot([], [], "x", color="blue", mew=1.4, label=f"other Table S1 cell ({n_all - n_rep})")
    axes[1].legend(loc="upper left", bbox_to_anchor=(0.06, 0.99), fontsize=10, framealpha=0.95)
    axes[1].set_title(f"Figure 3 with Table S1 values: {n_hi_hit} of {n_hi} values at 20-250 nM sit on a "
                      f"marker of their group's colour (\u00b1{RADIUS_PX / abs(Y1_PX - Y0_PX) * 80:.2f} RFU)",
                      fontsize=12)
    fig.tight_layout()
    (HERE / "overlays").mkdir(exist_ok=True)
    fig.savefig(HERE / "overlays" / "figure_3_overlay.png", dpi=110)
    print(f"Figure 3: {n_hi_hit} of {n_hi} Table S1 values at 20-250 nM have a marker of their group's colour "
          f"within {tol} (control +{CONTROL_SHIFT:g} RFU: {n_hi_ctl}); all concentrations {n_hit} of {n_all}")
    print("one-site fits (Bmax, Kd): " + "; ".join(f"BioRep {b}: {p[0]:.2f}, {p[1]:.2f}" for b, p in fits.items()))


if __name__ == "__main__":
    main()

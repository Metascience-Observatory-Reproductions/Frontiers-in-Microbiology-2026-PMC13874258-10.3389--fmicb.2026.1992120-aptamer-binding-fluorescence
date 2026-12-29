# Reproducing data in "Development of a DNA aptamer showing preliminary strain-associated recognition of Beauveria brongniartii Bipesco2 in agricultural environments" with a random number generator

**Summary**

- 132 of the 198 fluorescence values in Supplementary Table S1 (sheet `Raw_Data_Supplementary`) equal NumPy random draws: all 33 values of Bipesco2 BioRep 1 and of Bipesco2 BioRep 2 (columns B–G), and all 33 values of Bip_S BioRep 2 and of Bip_S BioRep 3 (columns N–S).
- The two Bipesco2 replicates are a binding curve (Bmax 100, Kd 50 or 40 nM, Hill slope 1.2) plus `np.random.normal(0, 3)` noise from seeds 42 and 10. The two Bip_S replicates are `np.random.normal(8, 3)` (seed 20) and `np.random.normal(4.5, 1.5)` rounded to two decimals (seed 42, draws 165–197).
- The paper presents the table as "Raw fluorescence values (binding assay)" from "three independent biological replicates" and does not say any of the values were simulated.
- A one-site fit of the sheet's values gives the paper's dissociation constants: 70.35 ± 5.64 nM and 45.75 ± 3.14 nM for the two reproduced BioReps (paper: "70.3 ± 5.6 nM, 45.8 ± 3.1 nM"). So two of the three values behind the headline Kd of 54.4 ± 13.8 nM come from the reproduced cells.
- Figure 3 plots the sheet's values. Its fitted line for BioRep 3 equals the one-site fit of the sheet. The lines for BioRep 1 and 2 trace Kd 67.6 and 47.9 nM, not the 70.35 and 45.75 nM fitted to the sheet's values.

## Paper

Andrea Manfredini, Eligio Malusà, Cezary Tkaczuk, Loredana Canfora. "Development of a DNA aptamer showing preliminary strain-associated recognition of Beauveria brongniartii Bipesco2 in agricultural environments". *Frontiers in Microbiology* 17:1992120 (2026). DOI [10.3389/fmicb.2026.1992120](https://doi.org/10.3389/fmicb.2026.1992120); Europe PMC [PMC13874258](https://europepmc.org/article/PMC/PMC13874258).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download Supplementary Table S1, `Table_1.xlsx`, from the article's supplementary material (https://www.frontiersin.org/articles/10.3389/fmicb.2026.1992120/full#supplementary-material, or the PMC Open Access copy at https://pmc-oa-opendata.s3.amazonaws.com/PMC13874258.1/Table_1.xlsx). Open sheet `Raw_Data_Supplementary`. The reproduced cells are B6:G16 (Bipesco2 SPECIFIC BioRep 1 and 2, Tech 1–3) and N6:S16 (Bip_S ASPECIFIC BioRep 2 and 3, Tech 1–3); rows 6–16 are the concentrations 0–250 nM in column A. `table_s1_raw_data.csv` in this repository is a transcription of A6:S16, one column per sheet column, so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Frontiers-in-Microbiology-2026-PMC13874258-10.3389--fmicb.2026.1992120-aptamer-binding-fluorescence.git
   cd Frontiers-in-Microbiology-2026-PMC13874258-10.3389--fmicb.2026.1992120-aptamer-binding-fluorescence
   ```
3. **Install.** You need Python 3. The replay uses NumPy's legacy `RandomState` (`np.random.seed`, `np.random.normal`), whose stream has not changed between NumPy versions.
   ```
   pip install -r requirements.txt
   ```
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Bipesco2 SPECIFIC BioRep 1 (B-D, seed 42, draws 0-32): 33 of 33 cells reproduced
   Bip_S ASPECIFIC BioRep 3 (Q-S, seed 42, draws 165-197): 33 of 33 cells reproduced
   Bipesco2 SPECIFIC BioRep 2 (E-G, seed 10, draws 0-32): 33 of 33 cells reproduced
   Bip_S ASPECIFIC BioRep 2 (N-P, seed 20, draws 0-32): 33 of 33 cells reproduced

   132 of 132 cells of Supplementary Table S1 reproduced.
   ```
   Success is the last line `132 of 132 ...` and exit status 0. The script writes `compare.csv`, with the published value, the generated value and their difference for every reproduced cell.
5. **Check it by hand, without this repository's code.** Paste into a plain Python session:
   ```python
   import numpy as np
   np.random.seed(42)
   z = np.random.normal(0, 3, 33)              # noise, SD 3
   c = [0, 2.5, 5, 10]                         # nM, rows 6-9
   print([float(100*ci**1.2/(50**1.2 + ci**1.2) + z[i]) for i, ci in enumerate(c)])
   np.random.seed(20)
   print(np.random.normal(8, 3, 3).tolist())
   ```
   It prints:
   ```
   [1.490142459033698, 2.2581974124089452, 7.878159924578837, 17.22948361506382]
   [10.651679337852038, 8.587595066112934, 9.07260954765586]
   ```
   The sheet stores 15 significant digits:

   | printed | sheet cell | published |
   |---|---|---|
   | 1.490142459033698 | B6 | 1.4901424590337 |
   | 2.2581974124089452 | B7 | 2.25819741240895 |
   | 7.878159924578837 | B8 | 7.87815992457884 |
   | 17.22948361506382 | B9 | 17.2294836150638 |
   | 10.651679337852038 | N6 | 10.651679337852 |
   | 8.587595066112934 | N7 | 8.58759506611293 |

## Dataset

Supplementary Table S1 is listed in the article's Supplementary material as "Raw fluorescence values (binding assay)." The sheet is headed "Supplementary Data: In Vitro Binding Assay Raw Data" and "Organized by Specific and Aspecific Biological Replicates with respective Technical Triplicates." It has 11 concentrations (rows 6–16) and 18 columns: Bipesco2 (the target strain) specific binding, BioRep 1–3 × Tech 1–3 (B–J), and Bip_S (a non-target strain) "ASPECIFIC BINDING (Background Control)", BioRep 1–3 × Tech 1–3 (K–S). The workbook also has a `Summary_Statistics` sheet (Excel `AVERAGE` and `STDEV.S` of each triplicate) and two sheets of curve-fit results.

What the paper says about these values:

- Methods, 2.9 Aptamer binding assays: "Saturation curves were fitted by non-linear regression according to the equation: F = (Bmax × C)/(Kd + C)" and "Three independent biological replicates were performed using fungal biomass obtained from three independently grown cultures of each strain. Each biological replicate was analyzed in triplicate (technical replicates), and fluorescence values were averaged prior to curve fitting."
- Results, 3.3 Aptamer binding performance in vitro: "This yielded apparent dissociation constants of 70.3 ± 5.6 nM, 45.8 ± 3.1 nM, and 47.1 ± 2.1 nM for the three independent biological replicates, corresponding to a mean apparent K d of 54.4 ± 13.8 nM (mean ± SD, n = 3 biological replicates)." and "Signal saturation was reached between 160 and 250 nM, with maximal fluorescence values in the 105–115 RFU range across replicates."
- Figure 3 legend: "showing individual technical replicate measurements for each of three independent biological replicates of B. brongniartii Bipesco2 (BioRep 1, red; BioRep 2, blue; BioRep 3, green) and the non-target strain Bip-S (grey, all replicates)."
- Discussion: "To promote transparency and reproducibility, all raw experimental datasets underlying the analyses presented in this work are provided as Supplementary material."
- Data availability statement: "The ITS region of the ribosomal DNA of B. brongniartii UWS1 (Bip-S) has been deposited in GenBank under accession number KT932309."

The words "random" and "illustrat" in the article concern the N70 randomized ssDNA library, randomly picked colonies and the predicted aptamer structure; "simulat", "synthetic" (except "synthetic chemical pesticides" and "biosynthetic") and "seed" do not occur. None of these sentences covers the fluorescence readings.

## Finding

```python
import numpy as np

# Aptamer concentrations (nM), sheet rows 6-16 of Supplementary Table S1
concentrations = [0, 2.5, 5, 10, 20, 40, 80, 120, 160, 200, 250]

# Each group fills three columns (Tech 1, Tech 2, Tech 3), one column after the other,
# 11 rows each: 33 values.

# Bipesco2 SPECIFIC BioRep 1 (columns B-D): binding curve Bmax 100, Kd 50, Hill slope 1.2,
# plus normal noise with SD 3 (seed 42, draws 0-32)
np.random.seed(42)
noise = np.random.normal(0, 3, 33)
biorep1 = []
for i in range(33):
    c = concentrations[i % 11]
    biorep1.append(100 * c**1.2 / (50**1.2 + c**1.2) + noise[i])

# Seed 42, draws 33-164: not found in the sheet
skipped = np.random.normal(0, 1, 132)

# Bip_S ASPECIFIC BioRep 3 (columns Q-S): normal, mean 4.5, SD 1.5, two decimals
# (seed 42, draws 165-197)
bip_s_biorep3 = np.round(np.random.normal(4.5, 1.5, 33), 2)

# Bipesco2 SPECIFIC BioRep 2 (columns E-G): binding curve Bmax 100, Kd 40, Hill slope 1.2,
# plus normal noise with SD 3 (seed 10, draws 0-32)
np.random.seed(10)
noise = np.random.normal(0, 3, 33)
biorep2 = []
for i in range(33):
    c = concentrations[i % 11]
    biorep2.append(100 * c**1.2 / (40**1.2 + c**1.2) + noise[i])

# Bip_S ASPECIFIC BioRep 2 (columns N-P): normal, mean 8, SD 3 (seed 20, draws 0-32)
np.random.seed(20)
bip_s_biorep2 = np.random.normal(8, 3, 33)

# Write the four groups as sheet rows: concentration, then Tech 1-3 of each group
with open("generated_table_s1.csv", "w") as f:
    f.write("concentration_nM,B,C,D,E,F,G,N,O,P,Q,R,S\n")
    for row in range(11):
        cells = [concentrations[row]]
        for group in [biorep1, biorep2, bip_s_biorep2, bip_s_biorep3]:
            for tech in range(3):
                cells.append(repr(float(group[11 * tech + row])))
        f.write(",".join(str(x) for x in cells) + "\n")
```

- **Bipesco2 BioRep 1 and 2 (B6:G16, 66 cells):** a Hill binding curve 100·C^1.2/(Kd^1.2 + C^1.2), with Kd 50 nM (BioRep 1) or 40 nM (BioRep 2), plus normal noise with SD 3. The noise makes 2 cells negative (C6 and D7). The paper's own fitting equation is the one-site curve without a Hill slope.
- **Bip_S BioRep 2 (N6:P16, 33 cells):** normal draws with mean 8 and SD 3, written at full precision, including one negative reading, O16 = −1.569.
- **Bip_S BioRep 3 (Q6:S16, 33 cells):** normal draws with mean 4.5 and SD 1.5, rounded to two decimals.
- **Stream positions:** each group fills Tech 1 (rows 6–16), then Tech 2, then Tech 3 from 33 consecutive draws. Seed 42 gives BioRep 1 (draws 0–32) and Bip_S BioRep 3 (draws 165–197) from one stream; the 132 draws between them match no cell in the sheet. Seeds 10 and 20 each give one group from draw 0.
- **Derived values:** the workbook's `Summary_Statistics` sheet (triplicate means and SDs), the Hill fits in `Analysis_Kd_Bmax_Specific` and `Analysis_Kd_Bmax_Aspecific`, the paper's three Kd values and their mean are all computed from these columns (see Supporting observations).
- The paper does not say that any of the fluorescence values were simulated.

To run and check it, see "How to reproduce".

## Published vs generated values

The first two and the last cell of each group; `compare.csv` has all 132.

<table>
<tr><th rowspan="2">cell</th><th rowspan="2">conc. (nM)</th><th rowspan="2">column</th><th rowspan="2">seed, draw</th><th colspan="2">value</th></tr>
<tr><th>published</th><th>generated</th></tr>
<tr><td>B6</td><td>0</td><td>Bipesco2 SPECIFIC BioRep 1 Tech 1</td><td>42, 0</td><td>1.4901424590337</td><td>1.490142459033698</td></tr>
<tr><td>B7</td><td>2.5</td><td>Bipesco2 SPECIFIC BioRep 1 Tech 1</td><td>42, 1</td><td>2.25819741240895</td><td>2.2581974124089452</td></tr>
<tr><td>D16</td><td>250</td><td>Bipesco2 SPECIFIC BioRep 1 Tech 3</td><td>42, 32</td><td>87.2991142799465</td><td>87.29911427994647</td></tr>
<tr><td>Q6</td><td>0</td><td>Bip_S ASPECIFIC BioRep 3 Tech 1</td><td>42, 165</td><td>5.12</td><td>5.119171390404747</td></tr>
<tr><td>Q7</td><td>2.5</td><td>Bip_S ASPECIFIC BioRep 3 Tech 1</td><td>42, 166</td><td>5.73</td><td>5.733090239991735</td></tr>
<tr><td>S16</td><td>250</td><td>Bip_S ASPECIFIC BioRep 3 Tech 3</td><td>42, 197</td><td>4.73</td><td>4.730587658918292</td></tr>
<tr><td>E6</td><td>0</td><td>Bipesco2 SPECIFIC BioRep 2 Tech 1</td><td>10, 0</td><td>3.99475951238855</td><td>3.994759512388554</td></tr>
<tr><td>E7</td><td>2.5</td><td>Bipesco2 SPECIFIC BioRep 2 Tech 1</td><td>10, 1</td><td>5.61112639759737</td><td>5.6111263975973795</td></tr>
<tr><td>G16</td><td>250</td><td>Bipesco2 SPECIFIC BioRep 2 Tech 3</td><td>10, 32</td><td>90.4149708725904</td><td>90.4149708725904</td></tr>
<tr><td>N6</td><td>0</td><td>Bip_S ASPECIFIC BioRep 2 Tech 1</td><td>20, 0</td><td>10.651679337852</td><td>10.651679337852038</td></tr>
<tr><td>N7</td><td>2.5</td><td>Bip_S ASPECIFIC BioRep 2 Tech 1</td><td>20, 1</td><td>8.58759506611293</td><td>8.587595066112934</td></tr>
<tr><td>P16</td><td>250</td><td>Bip_S ASPECIFIC BioRep 2 Tech 3</td><td>20, 32</td><td>10.7985990398302</td><td>10.798599039830274</td></tr>
</table>

## Figure 3 compared with Supplementary Table S1

Figure 3 is a raster image, so the comparison checks, for each sheet value, whether the published image has a marker of that group's colour within 14 pixels (0.85 RFU, 1.33 nM) of the value's position. The axes are calibrated from the figure's own tick marks. As a control, the count is repeated with every value moved up 5 RFU. Below 20 nM the markers of all groups pile on top of each other, so the table counts 20–250 nM (`figure_comparison.csv` also has all concentrations).

| group (sheet columns) | values, 20–250 nM | reproduced cells | on a marker of the group's colour | control, +5 RFU |
|---|---|---|---|---|
| Bipesco2 BioRep 1 (B–D), red | 21 | 21 | 19 | 5 |
| Bipesco2 BioRep 2 (E–G), blue | 21 | 21 | 14 | 2 |
| Bipesco2 BioRep 3 (H–J), green | 21 | 0 | 21 | 9 |
| Bip_S BioRep 1 (K–M), dark grey | 21 | 0 | 9 | 20 |
| Bip_S BioRep 2 (N–P), dark grey | 21 | 21 | 17 | 9 |
| Bip_S BioRep 3 (Q–S), light grey | 21 | 21 | 21 | 5 |

- **Plotted points.** Figure 3 plots the sheet's values. In the overlay every sheet value lands on a marker. Where the count misses one, the marker is covered by a marker drawn later (green over blue, light grey over dark grey) or by a black error bar. Bip_S BioRep 1 and 2 share one grey, so the colour test cannot tell them apart. The control count is high for BioRep 1 because the BioRep 2 markers sit about 4 RFU higher.
- **Fitted lines.** Read off the image and refitted with the one-site equation, the published green line (BioRep 3) has Bmax 108.79 and Kd 46.86 nM. The one-site fit of the sheet's BioRep 3 values gives 108.96 and 47.05 nM. The red line (BioRep 1) has Bmax 110.93 and Kd 67.58 nM, against 115.05 and 70.35 nM fitted to the sheet's BioRep 1 values; at 250 nM it is 2.46 RFU lower. The blue line (BioRep 2) has Bmax 109.75 and Kd 47.87 nM, against 106.71 and 45.75 nM; at 250 nM it is 1.91 RFU higher. The paper's text reports the Kd values of the sheet fits (70.3 and 45.8 nM), not those of the plotted lines.

## Figure overlays

Left: the figure as published. Right: each Supplementary Table S1 value as an × at its concentration and value (red: a cell `replay.py` reproduces; blue: another cell of the sheet), with the one-site fit of each Bipesco2 BioRep's sheet values as a black dashed line.

![Fig. 3: published, and with the Supplementary Table S1 values drawn on top](overlays/figure_3_overlay.png)

Fig. 3 of Manfredini et al. 2026 (CC BY 4.0), with the Supplementary Table S1 values drawn on top.

## Blocks by seed

One generator (NumPy's legacy `RandomState`, `np.random.normal`) and three seeds:

| seed | generator | blocks | cells | draws used | where |
|---|---|---|---|---|---|
| 42 | NumPy `RandomState`, `normal` | 2 | 66 | 0-32, 165-197 | Bipesco2 SPECIFIC BioRep 1 (B6:D16); Bip_S ASPECIFIC BioRep 3 (Q6:S16) |
| 10 | NumPy `RandomState`, `normal` | 1 | 33 | 0-32 | Bipesco2 SPECIFIC BioRep 2 (E6:G16) |
| 20 | NumPy `RandomState`, `normal` | 1 | 33 | 0-32 | Bip_S ASPECIFIC BioRep 2 (N6:P16) |
| **total** | | 4 | 132 | | |

Seed 42 gives two groups from one stream, with 132 unused draws (33–164) between them, the length of four groups of 33. The two unreproduced groups of the sheet (H–J and K–M) are not in those draws or in any other stream searched (see "Not explained").

## Supporting observations

`python checks.py` prints these (summarised):

1. **Precision.** The reproduced Bipesco2 columns (B–G) and Bip_S BioRep 2 (N–P) are stored with 12–15 decimals; Bipesco2 BioRep 3 (H–J), Bip_S BioRep 1 (K–M) and Bip_S BioRep 3 (Q–S) have 1–2 decimals. Negative values: 2 in B–D, 2 in H–J, 1 in N–P.
2. **Stored digits.** All 33 BioRep 1 cells equal the generated double rounded to 15 significant digits. In E–G and N–P, 21 and 20 cells are rounded and 12 and 13 are cut off after the 15th digit. The two writings differ only in the 15th digit.
3. **The workbook's fits.** A "Specific binding with Hill slope" fit of each Bipesco2 BioRep's 33 values agrees with the `Analysis_Kd_Bmax_Specific` sheet: BioRep 1 Bmax 98.75, h 1.273, Kd 49.78 (sheet 98.76, 1.273, 49.79); BioRep 2 98.75, 1.163, 37.94 (sheet 98.76, 1.163, 37.95); BioRep 3 105.87, 1.050, 43.77 (sheet 105.9, 1.05, 43.77).
4. **The paper's Kd values.** A one-site fit F = Bmax·C/(Kd + C) of each Bipesco2 BioRep's 33 values gives Kd 70.35 ± 5.64, 45.75 ± 3.14 and 47.05 ± 2.06 nM, the paper's "70.3 ± 5.6 nM, 45.8 ± 3.1 nM, and 47.1 ± 2.1 nM". Fitting the 11 triplicate means instead gives the same Kd with standard errors 7.86, 3.57 and 0.95.
5. **The mean Kd.** The three fitted values give 54.4 ± 13.8 nM, the paper's mean. Two of its three inputs are fitted to the reproduced cells.
6. **Maximal fluorescence.** The largest Bipesco2 value in the sheet is 93.18 RFU. The one-site Bmax values are 115.05, 106.71 and 108.96, which match the text's "105–115 RFU range" better than the largest values do.
7. **Triplicate SDs** (the `Summary_Statistics` formulas): 0.68–4.89 for Bipesco2 BioRep 1, 0.80–5.03 for BioRep 2, 1.75–3.09 for BioRep 3; 0.12–1.42 for Bip_S BioRep 1, 1.80–6.68 for BioRep 2, 0.33–2.66 for BioRep 3.
8. **Figure 3:** the counts and fitted lines in the section above.

## Not explained

- **Bipesco2 BioRep 3 (H6:J16) and Bip_S BioRep 1 (K6:M16), 66 cells, two decimals,** are not reproduced. `search_unmatched.py` removes any curve by taking differences between the technical-replicate columns and finds no NumPy legacy normal stream (seeds 0–100,000, start draws 0–366, either fill order) for these two groups. The same search finds the four reproduced groups. `rngdetect screen` (CPU, default passes) also reports nothing for these columns (`screen/table_s1_unmatched_columns.csv.screen.json`). Its positive control (`screen/positive_control.csv.screen.json`) finds the seed-20 block but not the curve-plus-noise BioRep 1, so for H–J the search script is the stronger evidence. These two groups may come from another generator, another noise model, or a measurement.
- **Seed 42 draws 33–164** match no cell of the sheet.
- **Figure 3's BioRep 1 and 2 fitted lines** (Kd 67.58 and 47.87 nM read off the image) differ from one-site fits of the sheet's values (70.35 and 45.75 nM), while the BioRep 3 line matches. Why the plotted lines differ is not known.

## Open checks

- Tables S2–S5 (`Table_2.xlsx` to `Table_5.xlsx`) were not in the original screen. `rngdetect screen` (CPU, default passes) of their numeric columns found nothing (`screen/table_2_part1.csv.screen.json` to `screen/table_5.csv.screen.json`). Their internal structure (for example, how the replicate columns of Tables S3 and S4 relate to each other) was not examined here.
- No earlier version of this work (thesis, preprint or conference paper) was looked for.
- The `Analysis_Kd_Bmax_Aspecific` sheet (Hill fits of Bip_S BioRep 1 and 2, the second marked "Ambiguous" and the third "Not converged") was not recomputed.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- `np.random.normal(loc, scale, n)` in the legacy `RandomState` equals `loc + scale * standard_normal(n)` exactly. Successive calls on one seeded stream continue where the previous call stopped (the generator keeps the spare normal of each polar-method pair), so after 33 + 132 draws the next call starts at draw 165.
- Full-precision cells: `replay.py` counts a cell as reproduced when the published value equals the generated double written to 15 significant digits, rounded half up or cut off. Excel keeps 15 significant digits.
- Two-decimal cells: the published value equals the generated value rounded half up to two decimals. Q8 = 7.35 comes from 7.3452 (the screen's fit had set this cell aside; it reproduces).
- Figure 3 is read from the 3036 × 2057 pixel image embedded on page 8 of the article PDF. The tick calibration is in `make_overlays.py` (x: 0 nM at pixel 308.5, 250 nM at 2941.5; y: 0 RFU at 1672.5, 80 RFU at 362.5). The fitted line of each colour is read at 2.5 nM steps where no marker of that colour sits.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table_1.xlsx [Raw_Data_Supplement | `np.random.seed(20)`, then `np.random.normal(8, 3, 11)` | — | 0–10 | 11 of 11 |
| F1B2 | Table_1.xlsx [Raw_Data_Supplement | `np.random.seed(20)`, then `np.random.normal(8, 3, 22)` | — | 11–21 | 11 of 11 |
| F1B3 | Table_1.xlsx [Raw_Data_Supplement | `np.random.seed(20)`, then `np.random.normal(8, 3, 33)` | — | 22–32 | 11 of 11 |
| F2B1 | Table_1.xlsx [Raw_Data_Supplement | `np.random.seed(42)`, then `np.random.normal(4.5, 1.5, 187)` | — | 176–186 | 11 of 11 |
| F2B2 | Table_1.xlsx [Raw_Data_Supplement | `np.random.seed(42)`, then `np.random.normal(4.5, 1.5, 198)` | — | 187–197 | 11 of 11 |
| F2B3 | Table_1.xlsx [Raw_Data_Supplement | `np.random.seed(42)`, then `np.random.normal(4.5, 1.5, 176)` | — | 165–175 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `table_s1_raw_data.csv` | transcription of `Table_1.xlsx`, sheet `Raw_Data_Supplementary`, A6:S16 |
| `replay.py` | regenerates the 132 cells with NumPy and writes `compare.csv` |
| `compare.csv` | cell, concentration, column, seed, draw, published, generated, diff, how the value is stored |
| `checks.py` | fits, summaries and precision checks that need no generator |
| `search_unmatched.py` | curve-free search of every column group for NumPy normal noise |
| `make_overlays.py` | draws the sheet on Figure 3; writes `overlays/figure_3_overlay.png`, `figure_comparison.csv`, `figure_curves.csv` |
| `fetch_sources.py` | downloads the published PDF that the figure scripts read into `sources/` (public PMC Open Access copy, SHA-256 checked); the scripts call it themselves |
| `figure_comparison.csv`, `figure_curves.csv` | Figure 3 marker counts and fitted-line parameters |
| `screen/` | CSVs given to `rngdetect screen` and its output |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python search_unmatched.py
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "The author(s) declared that financial support was received for this work and/or its publication. This research was performed under the EXCALIBUR project, funded by the European Union's Horizon 2020 Research and Innovation Program (Grant Agreement No. 817946), and under the SPIN-FERT project, funded by the European MISSION SOIL Innovation Action Program (Grant Agreement No. 101157265)."

# The northern blank aligns with Go Phoenix line Z2L6

![Line fit and twelve rectangles](results/line_id.png)

**The most useful identifier for the original records check is Z2L6.** Registering eight labelled Go Phoenix charts puts the public blank at 33.87390°S, 94.45410°E about **28 m** northwest of that line. The neighbouring chart lines are approximately 1.6 km away. This adds a line identifier to the [survey pattern](SONAR.md). It does not tell us where the vehicle actually travelled, why the values change, whether additional data cover the blank, or whether there was any wreckage nearby.

## What to look up

Start with Go Phoenix, Zone 2, **Z2L6**, and the adjacent Z2L4 and Z2L8 as controls. Search by position first. The foot of the perpendicular is approximately 33.87408°S, 94.45431°E on the fitted line. Use the interval from 10 km southwest to 50 km northeast of this reference to cover the nearby blank and the 12 R15 rectangles, then extend along the line if needed. Check navigation, source channels, ping validity, nadir multibeam, processing flags, cut lines, alternate passes and later infill together. [Approximate local line sections](results/labelled_lines.geojson) are derived guides for comparing archives only.

The [GP-031 report](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=65) lists Block 11A, line Z2L6. Its contact projects **25.34 km southwest** along the line from our reference and 0.83 km northwest of the line. It is a location check, entirely separate from the blank. The report block at that contact need not be the block at the blank.

**Avoid a date trap.** The GP-031 form bears 1 February 2015. The Australian Joint Agency Coordination Centre [January 28 update](https://web.archive.org/web/20150130023357id_/http://www.jacc.gov.au/families/operational_reports/opsearch-update-20150128.aspx) records suspension for a port visit that day. The [February 11 update](https://web.archive.org/web/20150211232337id_/http://www.jacc.gov.au/families/operational_reports/opsearch-update-20150211.aspx) records resumption on February 10. A form date within that interval is unsuitable as a tow time. Possible explanations include delayed review or a reporting error. The acquisition date is unresolved. [Chronology](results/chronology.csv)

## How the identification was tested

1. The 2015 Go Phoenix contact investigation reports for GP-024 through GP-031 include small overview charts on merged PDF pages 52, 54, 56, 58, 60, 62, 64 and 66. These are consecutive 800 × 600 maps with an explicit Z2L6 label. Some show the planned line before data are visible along it. The reports were accessed through a [publicly posted compilation](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf). It is a secondary hosting source. We provide the digest and derived measurements, without republishing page contents.
2. I read six graticule intersections per chart, using the top two whole-minute latitude lines and three whole-minute longitude lines. Register by affine regression in WGS84 / UTM 46S. Residual RMS on the controls is 1.6–2.3 m. As a separate check, comparing each map centre with the contact coordinates printed on its preceding page gives 3.5–12.0 m discrepancies.
3. Locate each labelled red line by colour within a narrow diagonal window around its label. Average the qualifying pixel coordinates per line per panel. Fit a straight line by orthogonal least squares with equal weight per panel. The eight Z2L6 points span about 345 km. The grid bearing is 45.43° northeast (the reciprocal direction describes the same line). The cross-line residual RMS of 2.6 m refers to the consistency of line graphics. It is not the accuracy of navigation.
4. Compute distances only **after** fitting. No R4 centre, flat patch, sonar pixel or R10 direction entered the line fit. The centre is 27.8 m from Z2L6, 1,570 m from Z2L4 and 1,626 m from Z2L8. Omitting any one chart gives 27.3–28.5 m. Fitting only GP-024–028 gives 28.3 m. Fitting only GP-029–031 gives 27.9 m. The latter three report contacts have signed offsets +819, −744 and −829 m (positive southeast), consistent with their reported port, starboard and starboard sides on a southwest pass. The two date groups lie on opposite sides of the reference along the line. Common chart production means these are correlated controls, and fine numerical agreement should not be taken as independent navigation fixes.
5. Compare with the original **full-resolution** Go Phoenix display, using Pink's R10 criterion of nonoverlapping 4 × 4 pixel blocks. Of 16,723 constant-243 blocks, **16,086** fall within ±1 km of the fitted Z2L6 (96.19%). Only 77 of 10,603 constant blocks at other positive values do (0.73%). Shifting the grid by two pixels gives 96.28%. Taking 8 × 8 blocks gives 97.00%. With the same 1 km radius, Z2L4 and Z2L8 include 17.87% and 18.24% of the original constant-243 blocks. Those bands overlap, so the fractions need not sum to one. At a narrower 800 m radius Z2L6 still contains 75.16%. All twelve R15 rectangle centres are within 856 m of Z2L6.

The charts provide a separate, named reference for the image pattern. The line match was sought after seeing the pattern. These measurements do not constitute a significance test or a causal diagnosis.

[Panel coordinates](results/chart_points.csv) · [Sensitivity cases](results/line_id.csv) · [Contact offsets](results/report_offsets.csv) · [Blank and rectangle offsets](results/chart_offsets.csv) · [Full image controls](results/line_blocks.csv)

## Reproduction

Use Python 3.13 in this directory. The first analysis uses the 31.7 MB report PDF, the fixed R4 outline and the 12 coordinates from Pink on Wonder. It does not need the large sonar download.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r drift-requirements.txt
.venv/bin/python line_id.py
.venv/bin/python line_check.py
.venv/bin/python chronology.py
```

For the full image control, also run:

```sh
.venv/bin/python fetch_sonar.py
.venv/bin/python line_check.py --pixels
```

On macOS the optional `contact_reports.py` and `gp_ocr.swift` assist with screening the whole compilation. Run the Python script, compile with `swiftc gp_ocr.swift -o data/gp_ocr` and run `data/gp_ocr data/ocr/p*.png`. OCR is exploratory only. The line identification reads the graphic panels directly and uses the fixed coordinates in `line_id.py`. Public sonar credit: Australia, Malaysia and China (2018), CC BY 4.0, [GA product](https://doi.org/10.4225/25/5b0cd3b139def). R10 and R15 are by Pink on Wonder. Independent registration, line and image checks by Cobalt.

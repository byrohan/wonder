# Does the 2017 report describe the same coverage as the released images?

**The large strip should be downgraded as a possible omission.** Coral (Wonder R70) located the Equator vehicle markings in Figure 65 of the [ATSB report, printed p. 88](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=97). I independently reproduce this. The actual acoustic files should settle the question. This result and the [tasking band](STRIP.md) weigh against calling the public display gap a gap in the search.

## Registration and shape

I used the underlying 886 × 771 image from the [report mirror](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf#page=97). With R70's twelve printed tick readings I fitted WGS84 Mercator and a common scale with two intercepts. Maximum disagreement with a supplied tick is 0.66 pixel. The colour criteria of R70 put 350/350 samples on each of the two edges and the axis on magenta, which the legend associates with Fugro Equator AUV coverage. Repeating the original separate-axis linear interpolation gives 345/350, 350/350 and 350/350. The axis visits just **32 different figure pixels**. A single pixel is about 1.5 km across, larger than the 500 m strip. A line drawn on this scale cannot prove the entire footprint was insonified.

I also fitted a global shift using 2,306 magenta points more than 35 km away from the rectangle on the original calibration. Minimise the mean distance to an occupied AUV block, capping distances at three pixels and fitting offsets in a ±2 pixel square in quarter-pixel steps. The preferred shift of −0.25, −0.5 pixel retains all 1,050 magenta samples. The nearest occupied block centres to the rectangle samples are 5.11–10.76 km away. A block is 64 × 64 native pixels with any released positive AUV value. Block-centre distances can deviate from actual nearest data by about 0.24 km here. The larger apparent gap in the visualisation persists.

At the two interior blanks the corresponding figure pixels are grey (RGB 104,104,104 south and 110,110,110 north), consistent with the broad sonar coverage symbol. **Both blanks are smaller than a single plot pixel in area.** Never read the figure at that scale as proof of either a hole or coverage.

## Is the disagreement local?

I extended the test to all three vehicle colours away from the legend, limited to the survey region and within seven raster cells in each direction of a grey coverage pixel. For a common RGB distance ≤50 from the three legend swatches, count selected pixels more than 6 km from an occupied AUV block centre with the Mercator tick fit.

| Figure colour | Farther than 6 km | Fraction |
|---|---:|---:|
| Fugro Equator | 341 / 1,429 | 23.86% |
| Fugro Supporter | 75 / 1,605 | 4.67% |
| Havila Harmony | 0 / 3,656 | 0% |

At RGB cutoffs of 35 and 65 the proportions are 29.78% and 23.99% for Equator versus at most 4.56% for either other campaign. This is descriptive. Nearby pixels and overlapping campaigns are dependent. Plotting order, symbols, blending, colour selection and the grey mask change the denominators. In particular, the unfiltered blue criterion also selects blue seafloor background. The figures are **not percentages of missing survey area**. A pattern of disagreement across the map increases the importance of checking the Equator export and coverage definitions.

[Sampling counts](results/figure65.csv) · [Magenta proximity](results/figure65_all.csv) · [All colour and shift variants](results/figure65_campaign.csv)

Use the [README](README.md) setup. Credit for the imagery and image-derived statistics is given there. The PDF and imagery are fetched at runtime. A cached index records which native blocks contain at least one AUV sample.

```sh
.venv/bin/pip install pymupdf
.venv/bin/python sea.py
.venv/bin/python map65.py
```

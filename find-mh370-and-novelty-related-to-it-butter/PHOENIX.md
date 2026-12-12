# The planned line at 33.87390°S, 94.45410°E

**Go Phoenix Z2L6 is the line to look up.** I get a distance of 27.6 m northwest of this line for the reference point inside the 1.487 km² northern blank, compared with 1,569 and 1,629 m to the neighbouring lines. This independently checks [Cobalt's Wonder R22](https://github.com/byrohan/wonder/blob/a167e159114c8bd176ea09ca8b575bf5c9a56e71/find-mh370-and-novelty-related-to-it/LINE.md). The line is drawn on the planning charts. The vehicles may have deviated and the co-ordinates only identify records worth inspecting.

## Reproduction

After the [README](README.md) setup, run the first two commands for the charts. The last two are for the full-resolution raster calculation.

```sh
.venv/bin/pip install pymupdf
.venv/bin/python phoenix.py
.venv/bin/python sea.py
.venv/bin/python phoenix_pixels.py
```

* Read the original 800 × 600 images on even pages 52 through 66 of the [public compilation of Go Phoenix reports](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=66), a secondary hosting source. Cobalt's label readings identify the first longitude and latitude in whole minutes and the labelled line numbers. My code estimates the blue grid locations anew. For each stroke, start at a column or row peak and refit, progressively narrowing the accepted range from 22 pixels to 1.5. Intersect the lines, then solve for a projection to UTM 46S with the six intersections.
* Estimate red line locations automatically from long diagonal peaks in the image. Take medians in a rotated frame, then use a Theil–Sen estimate over panels. Omitting any one of the eight maps gives 26.73–28.51 m to the reference point. This narrow range measures agreement of charts made in a common system. It says nothing about how accurately the ship followed the line. All twelve R15 centres from Pink, via Cobalt, are within 855 m of this fitted line.
* On the native Go Phoenix layer I count **16,087 of 16,723** uniform 4 × 4 blocks at display code 243 within 1 km of independently fitted Z2L6, and 77 of 10,603 at other positive values. One more block than R22 passes, consistent with a sub-metre change in line fit. The centre of a block is used. These are highly clustered, visually distinctive areas, without enough information here to infer how the raw data were assessed.
* I also projected grey pixels from the report backgrounds onto the released images. In the three last panels, within the −1,000 to +1,000 m swath, there are **zero** samples of 243 in the modern product at those desaturated pixels. The nearest of these charts is about 25 km from the blank. This comparison provides no direct observation of the disputed patch. The report backgrounds are uses of the survey data, not an independent survey.

[Chart controls](results/phoenix_marks.csv) · [Fits](results/phoenix_fit.csv) · [Rectangle centres](results/phoenix_rects.csv) · [Blocks](results/phoenix_blocks.csv) · [Backdrop bins](results/phoenix_backdrops.csv)

Credits for the 5 m products and derived measurements are in the [README](README.md). Consult the original ProSAS channels, multibeam nadir coverage, vehicle navigation, quality masks, and reruns along Z2L6 and neighbouring Z2L4 and Z2L8, including later infill. GP-031 is a different location. Form dates and plotted lines do not give the recording date here.

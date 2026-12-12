# Do predicted terrain shadows show up in public sonar?

**A test of the survey plan works at regional scale. Its use at an individual site is much less certain.** At an assumed 150 m altitude, the position of the 1,600 m Go Phoenix grid derived from charts gives the darkest relative display values at predicted obstructions among 16 parallel shifts. At 200 m this result no longer holds after matching slopes. Material, incidence angle, processing, overlap and terrain are all confounded. No probability of detection follows.

![Effect of shifting the grid](../results/search/shade_check.png)

## Test

Use the [Z2 chart reconstruction](PHOENIX.md) over 360 × 44.8 km including some beyond the proven survey lines. This test follows the grid phase wherever the Go Phoenix (GP) display has data. In UTM 46S, compute cell-centre paths from one metre above the bottom to bracketing lines within 1 km horizontally. Sample a bilinear depth model every 10 m. Use the last point 5 m short of each potential sonar position. Take the smallest required height across those lines. Test simulated obstruction at 150 and 200 m. Use this second, approximate implementation as a check on the field calculations. The public depth model resolves roughly 120 m. This interpolation cannot create new topographic detail.

* At 50 m intervals in each direction take a median of ten GP display values on a 25 × 10 m grid. Each block uses two along and five across samples, with a 12.5 m offset along track between the median support centre and the terrain path. Require all present, all 16 shifted calculations valid, and distance at least 200 m from a nominal line. The across-track range is cropped to allow the rays. This gives **4,289,358** eligible samples. None are independent ground truth.
* For each simulated obstruction compare its display median with the mean of clear samples in the same 10 km along-line block at the same across-grid coordinate. Require five controls. Compare all 16 translations from −700 to +800 m by 100 m. Keep the eligible population fixed. The obstructed and matched subsets vary. A negative difference means lower display values at predicted obstructions. The sign can depend on the display convention.
* Repeat with groups by absolute cross slope (steps of 0.05 capped at 0.4) and along slope (0.08 capped at 0.32), then also preserve cross slope sign. All slopes are dimensionless, measured on the interpolated grid. Along differences use adjacent 50 m samples, with a half difference at batch edges. **These are exploratory comparisons**, with the same observations contributing to many tests. Do not interpret the position of a minimum as an estimate of navigation error.

[Full shift test](../results/search/shading.csv) · [Finer slope matching](../results/search/shade_robust.csv) · [Local checks](../results/search/shade_cases.csv)

## What held up

The nominal grid at 150 m gives a mean difference of **−19.37** across 7,169 predicted obstructions on the 1–255 display scale. The two alternating sets of 20 km blocks give −19.73 and −19.01. A half-step translation of +800 m gives **+35.83** across 6,980. After matching slopes and cross slope sign the results are −13.31 and +9.62, but only 969 and 813 predictions find adequate controls. There is still a negative average at 150 m when removing each nominal line in turn with finer slope bins without the earlier saturation limits of 0.05 and 0.08 (793 matches, range −18.40 to −13.71). The 200 m signed result is just −1.78, with opposite signs across the alternating blocks. Finer matching quickly exhausts the data.

At **Q13** the calculated height needed for a clear path peaks at about **44 m** across 720 samples in the rectangle. No terrain blockage at the tested 150 m altitude appears here. Other parallel strips can be just as dark or darker. Start with the original quality polygon and reasons for its designation. No physical reason for a lower rating has been established here.

At **33.64943°S, 94.38711°E**, near the planned Z2L23, 15 of 16 samples in a local 200 m square have predicted obstructions. Fourteen of the 15 cells with complete image samples do. Their pooled window median over all 15 present cells is 28. In contrast at **34.52765°S, 93.81713°E** near Z2L18, none of 16 are obstructed and the window median is 144.25. These two sites were chosen for opposite field results. Look up actual track, altitude, look direction, shadow masks and later vehicle passes before attributing a dark patch to terrain. Seabed Constructor came close to both locations.

The [public rasters](README.md) and numerical adaptations are credited to Geoscience Australia and the governments of Australia, Malaysia and the People's Republic of China, 2018, CC BY 4.0. From the standard environment, with the published Q13 GeoJSON, run the following. Retain already downloaded source files.

```sh
python sea.py
python -m search.terrain_grid
python -m search.zgrid
python -m search.shading
python -m search.shade_check
```

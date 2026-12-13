# A common corridor after changing the sonar map scale

**If I could review one set of records, I would start with a 40 × 10 NM strip centred at 1.1624° N, 176.3332° W.** Its long sides are parallel to the reported 157°/337° direction. This is a comparison of models assuming the flight ended at sea while searching around Howland. Nothing in the calculations identifies an aircraft.

The strip holds **3.34–4.55%** of the normalized weight in the cases below. Its central position is 27.29 NM northeast of Howland. With s toward 337° and b toward 067°, it spans −7 to 33 NM along s and 19 to 29 NM along b. The lateral offset comes from the comparison. The radio report supplies no such offset.

## Why recheck the old survey boundary?

[Wonder R381 and R382](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) matched the 2009 Waitt data directly to the [Nauticos composite chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg). The resulting roughly 5.14 pixels per NM differs from the 4.79 obtained from the two islands. R381 gave the transform used here. The new alignment has strong support for the 2009 foreground. That still leaves the scale of the other surveys open.

I tested a different reference in regions **outside the Waitt data under both registrations**. Use NOAA's [ETOPO 2022 grid](https://doi.org/10.25921/fd45-gt74) at 15 arc seconds. A rougher seabed can produce more texture in a sonar image, although lighting direction, tow altitude and processing matter. Use local standard deviation of the image's mean RGB brightness, with Gaussian radius parameter 1.7 pixels. Compare with log-transformed terrain slope and a measure of short-scale relief. The correlations below compare two fixed transforms without refitting them.

| Portion of the image | Pixels | Slope, islands | Slope, R381 | Relief, islands | Relief, R381 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Northern, outside Waitt | 20,701 | .150 | .234 | .108 | .239 |
| Middle, outside Waitt | 5,252 | .152 | .409 | .300 | .471 |
| Southern, Waitt control | 15,128 | .282 | .277 | .274 | .294 |

* The preference holds for all 12 northern and middle comparisons across three texture widths and two terrain measures. It survives dropping any one 32, 48 or 64 pixel block at those grid spacings. These are highly dependent samples. Moving the reference up to 8 NM in half-mile increments can increase some correlations substantially. In the north, moving it 3.5 NM west and 0.5 NM south raises the new relief correlation to .329. In the southern control the two comparisons disagree about the preferred transform.
* This is exploratory support for trying the other scale outside Waitt. It cannot determine a precise registration, and the relief grid itself blends sources of varying resolution. Comparing mean brightness alone gave much less consistent results in preliminary checks.
* Use zero-based rows below 276 for north, 276–384 for middle and 400–559 for south. Stay more than four pixels inside the largest gray component. In each of the two transforms require the independent Waitt coverage fraction in the 2 NM cell to be under 0.001 for north or middle and over 0.8 for south. Relief is log one plus the smoothed squared difference of 1 and 7 cell Gaussian smooths of elevation. Slope is log one plus gradient magnitude of the 1 cell smooth. See [texture tests](scale-fit.csv) for the parameters and the shifts.

## Does it move the preferred square?

Retain measured Waitt coverage and roughness in their original geographic positions. Vary how much **additional** area the graphic implies. Use a 10 × 10 sample lattice in each 2 NM cell, with a second comparison on the original 5 × 5 lattice. Credit the additional fraction at 90% detection for this table. On [Olive's pooled flight model](https://github.com/byrohan/wonder/tree/b34ea2fe212b9bc41251ae252e9f777474be358e/find-amelia-earhart-olive) use the published pre-survey map. For these results optimize the **square** on a 1 NM grid.

| Graphic registration | Gray area in square NM | Additional area beyond measured cells | Modeled sonar detection | Best 20 NM square | Weight |
| --- | ---: | ---: | ---: | --- | ---: |
| Island marks | 4,092 | 1,971 | 34.69% | (15, 22) | 4.41% |
| Half the pixel shift | 3,809 | 1,683 | 32.70% | (86, −12) | 4.41% |
| R381 on the entire graphic | 3,559 | 1,434 | 30.92% | (83, −13) | 4.57% |

The [localized boundary test](RIM.md) also checks the change when the two placements disagree only inside a 10 NM square. The last centre lies at **1.9954° N, 177.3567° W** on the northwest rim. The shift from (15, 22) is 76.5 NM. These are two competing maxima with very similar weights. The nine regional-wind forecast cases in [FOCUS](FOCUS.md) still prefer the east. The 12 NM eastern overlap has no gray coverage under either transform. See [square results](scale.csv) and [graphic overlap](scale-areas.csv). The cells hold fractional coverage and the added fraction is the positive part of gray minus Waitt in each cell. This approximates the overlap. No raw Nauticos track log was available.

## Choosing one area across the studies

Use the nine regional cases and Olive. For each, test five pixel positions from the original to the R381 transform in quarter steps and three assumptions about added detection (50%, 90%, 100%). This yields **150 related cases**. Apply the adjustment after pooling the pre-survey maps. Project by area intersection between the 2 NM east/north grid and 1 NM s,b grid. Keep tails outside the chart in the denominator. This pooling order accounts for small differences from the original per-stratum estimates.

At each integer centre with at least 20 NM of grid on all sides, compare a 20 × 20 NM square, a 40 × 10 NM rectangle and its transverse version. For each case divide a region's share by the maximum across all three shapes anywhere on the grid. Choose the largest worst-case ratio. All three shapes have 400 square NM of area.

| Best by shape | Centre (s, b) | Weight | Minimum relative to the best available |
| --- | --- | ---: | ---: |
| Square | (18, 24) | 3.21–4.38% | 84.63% |
| Long axis 337° | (13, 24) | 3.34–4.55% | 87.15% |
| Long axis 067° | (7, 24) | 2.59–3.27% | 58.84% |

See [PLANS](PLANS.md) for a smaller square within this strip and for the separate unbinned retest of earlier strips. The chosen strip is a compromise, selected and measured on these maps. With persistent wind error carried through descent it falls to **2.16–2.74%**. Including those cases shifts the common strip to (8, 20). [Parallel steps](LADDER.md), duration changes and an actual diversion are separate sensitivities. Calendar dates and data sources are shared, so this is not independent corroboration.

The overlap of the long strip, the two other strips centred at (6, 20) and (18, 28), and the [12 NM square](FOCUS.md) is just 12 × 2 NM near 1.2698° N, 176.3787° W. **Only 0.20–0.29%** is inside this intersection in the 150 cases. Geometric agreement alone is a poor way to shrink the search. NOAA's [bathymetry inventory](COVERAGE26.md) colours 20.58% of the full strip and 22.89% of this small intersection. The density layer cannot imply prior aircraft detection.

## Reproduce

Use [FOCUS](FOCUS.md), [COVERAGE26](COVERAGE26.md), pyproj and netCDF4. NOAA National Centers for Environmental Information (2022), [ETOPO 2022 15 Arc-Second Global Relief Model](https://doi.org/10.25921/fd45-gt74), accessed December 13, 2026. See [TERRAIN](TERRAIN.md) for the underlying Waitt, Rissolo and Dessner data and noncommercial research attribution. No survey image is distributed here.

```sh
python3 chart_scale.py --out sources/scale
python3 review_areas.py --out sources/howland-review
```

[Joint choices](scale-joint.csv) · [Fixed areas by model](scale-fixed.csv) · [Geometric intersections](scale-overlap.csv). The R381 affine coefficients are in [chart_scale.py](chart_scale.py), using WGS84 range and bearing relative to 0.807176° N, 176.617361° W. The study windows themselves use our earlier approximate local chart. Area exports in GeoJSON and KML use longitude first. The KML hides some overlapping comparisons by default. Neither file is suitable for navigation.

# Five days of surface searching at the CSIRO example point

**Update** — [The AMSA vector layer](SAR.md) changes the BRAN2016 low-windage count on March 29 from 19 to 53. Use the vector totals for geographic membership. The chart exercise below is retained to show its error.

**At 30.5°S, 97.86°E the published simulations give very different opportunities by wind response.** In both BRAN versions, every 1.2% path enters the plotted search bands at least once. At 3%, 47 paths in one version and 23 in the other miss all five days at the reference time. A band can be many kilometres wider than the distance at which crews could spot an object.

![Five-day footprints and simulated positions](results/swaths.png)

### Replacing an illustrative fraction with path counts

Griffin and Oke's [CSIRO Part IV, section 2 and Figures 2.1–2.2](https://www.atsb.gov.au/sites/default/files/media/5773567/mh370_ocean_driftiv_oct2017.pdf#page=9) illustrates search opportunities with half of a debris field in the search area each day. Its authors explicitly flag uncertainty in individual locations, object numbers and effective sweep widths. I recovered the **four linked trajectory files**, including the two high-windage cases plotted for only one of the five dates. I counted the model objects within each day's reconstructed markings at 06:00 UTC, between daily fixes. A hit here means only that a position falls in the coloured footprint. One object may contribute once per day.

| Model and windage | Mar 28 | Mar 29 | Mar 30 | Mar 31 | Apr 1 | Total object-days | Paths ever inside | Days per path |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BRAN2015, 1.2% | 16 | 115 | 198 | 103 | 64 | 496 | 199/199 | 2.49 |
| BRAN2016, 1.2% | 4 | 19 | 196 | 85 | 161 | 465 | 199/199 | 2.34 |
| BRAN2015, 3% | 0 | 0 | 52 | 112 | 13 | 177 | 152/199 | 0.89 |
| BRAN2016, 3% | 2 | 1 | 0 | 176 | 0 | 179 | 176/199 | 0.90 |

The two low-windage totals are close to the 2.5 days implied by the example. The individual days vary sharply. March 30 contains 198 and 196 of the 199 low-windage paths, while March 31 supplies 176 of the 179 high-windage object-days in BRAN2016. This last case depends particularly on what actually happened on that day. The table concerns only these five dates and this one launch example.

If one retains the report's **illustrative** 200 objects and a sweep width equal to 10% of spacing, multiplying the last column by 20 gives 49.8, 46.7, 17.8 and 18.0 expected encounters respectively. This assumes uniform relative placement perpendicular to tracks and repeated opportunities with the same effective width. It counts repeats. Those inputs are unknown, and the ratio might itself vary with windage, object size or weather. No probability of a detection or of the wreck's location follows from this arithmetic.

### How to check the result

1. The [archived KMZ manifest and file hashes](bran.py) correspond to BRAN2015 and BRAN2016 low and high windage non-flaperon simulations. Each contains 199 paths with matching initial coordinates at 01:00 UTC on 8 March. They begin on **two rings** of approximately 2 and 3 NM radius (99 and 100 objects). Their mean days inside at 06:00 UTC range from 2.33 to 2.51 at 1.2% and 0.86 to 0.92 at 3% when separating the two rings. This checks for sensitivity to the particular launch layout. [Ring radii](results/launch_rings.csv) · [Counts by time and ring](results/bran_counts.csv)
2. Use the [white-path registration](BAND.md) to align the two figures. Read groups of strokes from the yellow marks overlaid on the chart. Rotate each day to roughly horizontal. Approximate contiguous strokes as touching strips with round ends. Fit a small shear, tilt, quadratic curvature and endpoints separately on each model's panels, relative to the manual estimates in [swaths.py](swaths.py). Count coloured and blue pixels near edges, ignoring most white occlusions and masking the persistent arc and seabed marking. Shared initial outlines and background mean these two fits are correlated. The fit to one panel scores 0.945–0.995 intersection over union on the other among classified pixels. Some arrows also count as blue. Geometry under occlusions remains uncertain. [Parameters](results/swath_fit.csv) · [Widths](results/swath_bands.csv) · [Fit tests and approximate visible areas](results/swath_test.csv)
3. Compare stroke widths with the 14, 15, 12, 16 and 12 NM spacings in [ATSB Table 14, printed p. 28](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=37). The table's daily areas refer to planned coverage in the CSIRO discussion. They are not imposed on the fitted bands. The clipped rendered areas can be much smaller, particularly on 28 March. Check the positions of all 57 located frames on the three dates with entries in the [public RNZAF compilation](README.md). All are inside for 12 registrations × 4 band fits. The closest is within 1 km of a boundary. The photo positions were known during development and were not fit constraints. [Photo margins](results/swath_photos.csv)
4. Take signed distance to the union on a 4× supersampled chart. The central case uses the average of the two fitted parameter sets and the pooled registration. Repeat with each separate fit, the manual version, and all registrations. Vary edges inward and outward by 2 and 5 chart pixels (about 5.3 and 13.2 km). Sample at 15-minute intervals from 00:00 to 12:00 UTC each day by linear interpolation of the KMZ fixes. For the widest time envelope, allow **each path each day** any of these 49 times, even independently across objects and models. This deliberately overstates timing freedom within that window. The sampled envelopes separate. Low windage gives at least 369 object-days, high windage at most 313. For each low-windage path and geometry there is a day on which all 49 samples remain inside even after 5-pixel erosion. These are discrete sensitivity tests. There are no bounds on true flight times, ocean model errors or departures from linear interpolation. [Per-path central margins](results/bran_margin.csv) · [All sensitivity tests](results/bran_sensitivity.csv)

Other current products can behave differently, even at the example coordinates. No object is identified and no launch point excluded by this test.

### Reproduction

Run `python3 swath_check.py` with the standard library to recalculate the central counts from the signed margins and check sensitivity table extrema. For the full test, install the [requirements](README.md), then run the following. The four small KMZs and the report are fetched from archived public links. No ocean model download is needed.

```sh
python footprints.py
python bran.py
python register.py
python swaths.py
python overflight.py
python swath_check.py
python plot_swaths.py
```

Subpixel optimizer changes can affect objects near a boundary. Results include a hand-drawn geometry alternative. Files use day index 0 for March 28 and index 4 for April 1. Positive margin means inside, positive erosion shrinks the area.

# A first records window on Go Phoenix line Z2L13

**Ask for the original quality polygons and all accepted sonar near 33.0400°S, 95.2176°E, from 33.06896°S, 95.18387°E to 33.01102°S, 95.25130°E. Start with Z2L13. Include Z2L11, Z2L15, alternate lines, multibeam, reruns and later vehicle missions.** The [9 × 0.2 km rectangle Q13](../results/search/gp_query.geojson) helps to look up records. It is our selection within a tracing of a figure. The original polygon could be elsewhere or already resolved. No contact, failed pass, unsearched area or change in aircraft-location odds has been demonstrated.

![Across-track line context and actual display](../results/search/gp_query.png)

## What the report establishes

The [2022 review, PDF pp. 8–9](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf#page=8) reports a 21.7 km² elongated lower-probability-of-detection feature shown in part in Figure 3. The 40 NM review as a whole concluded that an aircraft field was highly unlikely in that region. The [2017 report, PDF pp. 95–97](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=96) distinguishes reduced confidence from gaps. Such areas can contain valid returns. Many were not revisited initially, but there was infill and repeat coverage. The original assessment cannot establish the status today.

The four disjoint segments in [quality_control.py](../quality_control.py) come from Pink, Wonder R6. Pink reported registering the figure to graticule ticks. We have **not** independently registered that Figure 3. Treat the tracing, its identification, corridor width and all offsets as conditional. In [R103](../VISIBILITY.md) we retained three parts, L1–L3, totalling 87 km based on other imaging and later coverage constraints. Here we identify the survey line to check and a smaller section for the first request.

## Findings on planned lines

* Previously we fitted Z2L4, Z2L6 and Z2L8 on eight maps in a public compilation of [Go Phoenix contact reports](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf), using label information from Cobalt's R22. See [the original study](../PHOENIX.md). Fix Z2L6 from that fit at grid bearing 45.432001° in WGS84 UTM 46S. Set positive offsets northwest and hypothesise 1,600 m grid steps. Relative to Z2L6 an even line n lies at 1,600 × (3 − n/2) m and an odd line at 1,600 × (2.5 + n/2) m. This is the regular plan, with possible departures.
* Separate maps on PDF [p. 35](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=35) and [p. 48](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=48) label Z2L13. Register them with 2-minute border ticks and graticule labels, solving for four parameters independent of contacts and the red lines. The first map appears several times. Count once. For each diagonal take the median position of red pixels in its neighbourhood. These place [Z2L13](../results/search/gp_odd.csv) **14,395 and 14,380 m NW** of the earlier Z2L6 fit vs 14,400 m from the pattern. The map resolution is about 42 and 21 m per pixel. Reprojection discrepancies of six [red contact dots](../results/search/gp_dots.csv) range from 12 to 71 m. The charts show other blocks and require extrapolating toward the northeast.
* Numeric fields extracted from vector outlines and three pages of embedded text yield [45 distinct forms](../results/search/gp_forms.csv) from the 99 pages. Line labels, side and range are manually indexed. Thirty records supply both an unambiguous directional reading and one selected range. P and S in the side field denote port and starboard, SE is explicit geographic direction. The grid places 30/30 on the recorded side and 27/30 within 150 m of signed range. The median absolute difference is 24.8 m. GP-002, 033 and 041 differ by 265, 199 and 488 m. Taking all 34 single ranges regardless of direction gives 31 within 150 m. These are internal comparisons. A form's range need not be horizontal distance, and its position may have been derived with the same chart. The GP-041 form has ZL20N and an associated filename identifying Z2L20N. Do not equate form dates with collection dates.
* All 45 have a positive GP display cell within 5 m. Eighteen have another product that close. **The display count can miss an actual repeat.** [GP-044, PDF p. 90](https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=90) describes the same target on Z2L12S as the Z2L14S report on p. 88. No second display product occurs within 1.5 km. GP-038, pp. 77–79, likewise has imagery labelled Z216S as well as the Z2L18N form. GP-047 appears in the Z2L28 file with an extra Z2L26 view on p. 97. None is in Q13. [Comparisons](../results/search/gp_comparison.csv)

## Why this part of the strip

The [four R6 lines](../results/search/gp_lpd.csv) are 282–541 m southeast of Z2L13. In the regular plan Z2L11 is at least 1,059 m away and Z2L15 at least 1,882 m away. A standard 1,000 m half swath is a useful scenario given the reported ProSAS operating width ([2017 report p. 68](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=68)). The sub-kilometre inference is fragile. Look up all three lines.

1. Divide the three earlier requests into [87 whole kilometres](../results/search/gp_km.csv). For each, use its maximum projected centreline separation d from Z2L13. Add the 100 m query half-width and a combined lateral error allowance e. Require d + 100 + e to be less than 800, the tested reach, and 1,600 minus that reach. These conditions keep line 13 nearest and in range and the two ordinary adjacent lines out of range, **only under these plan assumptions**. No minimum useful range is assumed.
2. For a first audit prioritise sections where another public product is at least 1,500 m from the centreline and the available later ship chords stay at least 5 km from the box. For the first use R103 distances at 25 m spacing with 13 m subtracted. For the second compute distances to the projected segments themselves. These are exploratory thresholds after looking at the data. AUV travel easily makes the ship filter insufficient to infer coverage. The ship filter is a triage preference. [Coverage sources](../TRIPS.md)
3. With e = 150 m and 1,000 m reach, only kilometres 10–19 of the original third trace remain. The navigational fit alone cannot justify 150 m as a bound. This number is shared between any trace and track errors, and the trace error is unknown. At 100, 160, 175 and 200 m the totals are 24, 6, 2 and **zero km**. At 1,100 m reach and 150 m allowance none remain. Without the ship and alternate-layer filters 18 km remain at the primary settings. The line number is a much stronger result than the choice of exactly nine kilometres.
4. [Independent polygon check](../results/search/gp_independent.csv) counts 71,163 of 71,163 positive Go Phoenix centres, zero in the three other products. Closest second product is an AUV display pixel 1,565 m from the box. Ellipsoidal area 1.79954 km². At the corners and densified boundary the estimated distances to lines 11, 13 and 15 are 1,151–1,382 m, 217–449 m and 1,817–2,049 m. The tight end has only about a metre to spare in this model. The centreline is 4.14–4.28 NM NW of the GA survey arc and 2.08–2.21 NM NW of the other reference. [Later ship checks](../results/search/gp_query_voyages.csv) should include Seabed Constructor around 3 March 2018, 20–21 UTC and Armada 86 05 around 5 December 2026, 06–06:30 UTC. The source snapshots yield closest surface segments approximately 5.05 and 7.46 km away. These are starting points for checking the full missions.
5. Retire Q13 if the true quality polygon is elsewhere or if original or later imagery provides adequate independent coverage. If an unresolved issue remains, obtain a professional review of the actual returns, line deviations, saturation, shadow and quality flags and the extent of all infill before considering another survey. No claim of hidden aircraft debris follows from this procedure.

![Sensitivity](../results/search/gp_stress.png)

## Checks that did not improve the plan

The public image texture changes around the plotted lines. A 10 m by 25 m grid covers 360 × 44.8 km. A single [sharp ridge rule](../results/search/gp_ridge_test.csv) tends to pick a seam, with 157 m median error at ±1,250 m along and ±300 m across. A [pair of edges](../results/search/gp_mid_test.csv) separated by 260–400 m gives a median error of 28 m and 19/30 within 100 m using ±1,250 m along and ±500 m across. The simple grid already gives 26/30. Near Q13 the apparent [edge midpoints](../results/search/gp_mid.csv) for line 13 lie within 25 m of plan in ten consecutive 1 km bins centred at 111.5–120.5 km along track. This is a weak image consistency check. Products may be clipped or positioned using planned geometry.

In another test, locally standardise the image and cross slope in 25 m squares and examine their product at the line spacing. Its Fourier phase gives an apparent direction, modulo one line spacing. For GP the median circular discrepancy from the 30 signed ranges is 132 m versus 668 m after a half period shift. For the tow product the sign reverses against ten conditional signs from the earlier nominal-line bounds. This illustrates the danger of assigning a viewing direction from display brightness alone. The image methods were explored using familiar data. No revised towfish tracks were used.

## Reproduce

Use the [standard environment](README.md). The GP reports are on a secondary public host. Only factual metadata and derived statistics are included. The geometry and GP forms do not require sonar downloads. The regular Phase 1/2 inputs are large, so reuse existing verified files. The full audit assumes the pinned files in results/visibility and the native rasters and terrain grid from [the search tests](README.md). All sonar visualisations and adaptations credit Geoscience Australia and the governments of Australia, Malaysia and the People's Republic of China, 2018, CC BY 4.0. The tracing is credited to Pink and the original graticule study to Cobalt. Additional credits in [VISIBILITY.md](../VISIBILITY.md).

```sh
python -m pip install pymupdf==2.2
python phoenix.py
python -m search.phoenix_forms
python -m search.odd_chart
python sea.py
python -m search.terrain_grid
python -m search.gp_trials
python -m search.gp_query
python -m search.check_gp
python -m search.zgrid
python -m search.gp_ridge
python -m search.gp_midpoint
python -m search.query_plot
```

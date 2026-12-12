# Which terrain is still worth a look after reconstructing survey lines?

**The clearest test of a possible terrain shadow is near 36.84321°S, 89.86499°E. Ask first about 17NW in Fugro block 16A and views from the southeast.** The more direct *documentary* lead is still [Z2L13 and Q13](PHOENIX.md). This research cannot locate MH370 or establish that either site lacked adequate sonar coverage. The numbers below are frequencies in deliberately chosen synthetic layouts. They are not detection probabilities or a posterior over locations.

![Deep-tow cross-section at the first southern terrain lookup](../results/search/ridge_view.png)

[Records request](REQUEST.md) · [GIS index](../results/search/lookups.geojson) · [Google Earth file](../results/search/lookups.kml)

**Fast check.** With dependencies installed, run `python -m search.replay` from the parent folder. It needs no regional downloads. It reads the [81 × 81 elevation cutout](../results/search/example/bed.csv), [site geometry and credits](../results/search/example/site.json) and earlier contact table. It regenerates four sets of 16,384 layouts and compares 16 counts against the published table. The clip is an adaptation of public Phase 1 elevation data and can be rebuilt using `python -m search.replay --extract` after the regional terrain step.

## The archive test

The first southern point is at about 3,432 m depth, 15.00 and 12.95 nautical miles northwest of the two reference arcs. Every one of 122,723 native deep-tow pixel centres within 1 km has a display value. No other public product was found within the 1.5 km measurement radius. In the [later surface-track sample](../TRIPS.md) through 12 December 2026 at 10 UTC the closest qualifying chord is 56.88 km away. The approximate [2018 outline](../FIGURE65.md) is a separate proxy. None of these tests rules out coverage by another pass or another vehicle.

* Request actual towfish navigation, altitude, line-keeping, unusable ranges and side-scan imagery on **16NW, 17NW and 18NW**, original quality and shadow polygons, central multibeam and all infill. Include other blocks where necessary. Check for a clear look from the southeast and for later missions. Retire the lead if adequate independent imagery exists. Do not order a survey from these results.
* The simple numbered-line reconstruction puts the likely nearest line about **506 m northwest** of the point. An exploratory [texture method](README.md) on the published image peaks at 478 m northwest. When the central 800 m are excluded, the two ends of the window yield 623 and 613 m northwest. A second peak lies 488 m *southeast*, with a score only 9% lower in the full window. It may mark a processing edge. A real view there could overturn this entire hypothesis. The method was weak on [known contacts](../results/search/offset_test.csv).
* On the illustrated perpendicular slice, the ridge rises about **24 m** above a ray from 150 m above the local bottom to one metre above the target bed. The same nominal ray from a position 850 m farther southeast is clear. The second position illustrates a possible view only. [Slices and depth](../results/search/tow_rays.csv) · [Image offsets](../results/search/tow_texture.csv).
* At **36.47678°S, 90.22477°E**, try 23NW–25NW including outer survey blocks. The line index favours 24NW. This point is farther from both arcs, 21.42 and 19.39 NM. The closest retained surface chord is 16.27 km away. The texture estimates disagree by 375 m between the two ends. A third case at 37.22721°S, 88.95006°E near 26NW has a nominally clear central ray, and a perpendicular grid already removes full obstruction in the retest. Give it lower priority.

## What changed the outcome?

Each entry refers to the same 16,384 fresh layouts per case and per site, split between four scrambled Sobol sequences. Each point in a synthetic field must be obscured by the seabed from every modelled view to count. Use the same line grid for all 32 points in one field. Viewpoints follow the field along the survey line. Fitted spacing varies among feasible affine plans, with the 150 m shift test and up to 5° rotation below. Only the modified assumption changes in each row.

| Test | 17NW example | 24NW example |
|---|---:|---:|
| 200 × 200 m, 1 m high, 150 m vehicle height | 39.42% | 31.90% |
| Vehicle height 200 m | 20.89% | 21.83% |
| Field 600 × 200 m | 6.59% | 4.98% |
| Field centre allowed to move 350 m | 13.78% | 10.37% |
| Second pass with independent shift on same lines | 19.04% | 17.16% |
| Add perpendicular survey at independent offset | 3.61% | 3.80% |
| Add lines halfway between | 0 / 16,384 | 0 / 16,384 |
| Use second texture peak instead | 0 / 16,384 | 0 / 16,384 |

[Stress tests](../results/search/tow_stress.csv) · [Replicates](../results/search/tow_stress_reps.csv) · [Range assumptions](../results/search/tow_reach.csv) · [Vertical perturbations](../results/search/elevation_summary.csv) · [Interpolation test](../results/search/facets.csv)

1. The [Fugro report, p. 223 of the ATSB PDF](https://www.atsb.gov.au/sites/default/files/media/5773565/operational-search-for-mh370_final_3oct2017.pdf#page=223) describes the later 1,700 m plan. It distinguishes a 1,110 m range setting from the 1,000 m considered acceptable for detection. We grant full coverage to 1,000 m *horizontal* distance, including the nadir. At 1,110 m horizontal reach the 17NW figure falls to **10.82%**, or **0.81%** for the wider field. At 1,200 m the compact result is **0.55%**. This tests optimistic reach assumptions. A 1,000 m slant limit gives 39.54% for the compact field using 1 m ray steps.
2. Holding the spacing at 1,700 m only and resampling the feasible intercept gives 41.58% and 51.33% for the two primary examples. Leaving each numbered NW contact out of the fit in turn gives 32.51–39.52% and 21.31–31.92%. These are conditional on a shared grid in the first place. The two arc references are for distance checks. Neither is a known flight path.
3. Replacing bilinear interpolation with planar facets split on opposite diagonals changes the first result to **37.60% or 42.47%**. The halfway pass still brings both to zero. These comparisons march the ray at a maximum step of 1 m. The original interpolated grid spacing around the sites is about 120 m on the ground, so finely stepped rays still share a coarse model. Depth perturbations with 15 m standard deviation, Gaussian smoothing of one grid cell, and new standardisation give a 10th–90th percentile span of **22–49%** for site one over 48 test surfaces, with 4,096 common layouts. These synthetic errors are sensitivity tests with no measured frequency in the real data. A constant vertical offset would cancel from the geometry.
4. A return or acoustic shadow from a real field is much more complicated than a straight path to a point. The model omits sonar processing, scattering, sound-speed refraction, bottom composition, unmapped small relief, altitude control and the distribution of real wreckage. No attempt was made to train detection against a known aircraft debris field.

## How the search was narrowed

* Start with the [terrain screen](README.md) and four public display products. A preliminary candidate has full ray support in all model directions on the grid in its 200 m disk, only the same one non-AUV product at those grid centres, and at least one blocked phase in the primary or perpendicular single-point test. For each centre use the minimum of six neighbourhood mean obstruction scores (reference, headings ±15°, altitude 200 m, taller objects and denser lines). Keep centres scoring at least 0.01 and provisionally under 25 NM from each arc. These cutoffs are modelling choices. Include 2,000 systematically seeded random controls from the lower-scoring pool.
* The main run has **22,927 selected + 2,000 comparison centres**. At each, run three sets of 4,096 layouts. Use 32 points scattered on a rotated 200 m square at 1 m above the interpolated bed. The centre is uniform by area within 100 m. Alternate sets stretch the field to 600 × 200 m or smooth the seabed with a Gaussian of 0.7 grid cells. Vary spacing from 1,600 to 1,800 m, heading ±15° around the local GA arc direction, and position over one spacing. Require a valid depth on all necessary rays for each layout. Use only sites with at least 95% valid layouts in every set for comparisons. These are correlated modelling trials. Repeating the same simulated conditions across centres helps comparisons, but does not create independent evidence.
* For every sample, test both bracketing lines within reach. Count a block if the terrain rises above a ray to a simulated sonar at 150 m above the bed. Also try 200 m and a raised path. For the latter take the greater of nominal height or the elevations needed for 150 m clearance within 1 km along track, allowing 10 m descent per 100 m traveled and sampling every 50 m. Include a second grid perpendicular to the first with independent phase. All comparisons retain the same valid layouts within each set.
* [Regional totals](../results/search/atlas_summary.csv). Among **21,809** qualifying selected centres, 1,260 had ≥5% completely hidden layouts in the compact nominal case. Only 156 did so across all four compact comparisons (nominal, higher, raised, smoothed). Adding the wide nominal case left **one** at that threshold. No centre reached 5% after also requiring obstruction from perpendicular looks. Among 1,926 qualifying comparisons none reached 1% in all four compact comparisons. The controls are lower-scoring by design.
* [Go Phoenix repeats](../results/search/gp_layout_summary.csv). For 7,435 of the above sites repeat with 2,048 layouts for each of five settings. Convert chart directions and spacing to local ground units. Compare phase free, fitted plan, common lateral offsets up to 150 or 300 m, and larger field with the 150 m offset. Use ±2° except the fixed plan. Restrict central bracketing line numbers to odd lines through 23 and even through 28. Of 6,493 qualifying bounded study sites, 1,620 had at least one complete obstruction with unknown phase, only 182 on the fitted plan and 397 with a 150 m shift. Only 27 had positive counts in every compact test of fixed and both shifted plans at nominal, high and raised heights. See the separate [brightness check](SHADING.md).
* [Site screening](../results/search/threshold_summary.csv) · [All retained and rejected cases crossing cutoffs](../results/search/thresholds.csv). In addition to ranking with a 2.5 km separation within lists, check **every centre** crossing five exploratory thresholds. Use a positive minimum across the nine GP compact tests, ≥1% across the three nominal GP plan placements, ≥1% for GP ±150 m alone, ≥0.5% for the two-view regional test or ≥0.5% for a regional minimum combining the four compact settings with raised and higher views of the wide field and a raised view of the smoothed bed. These overlapping lists give **384 unique centres**.
* Require each arc to be within 25 NM by the finer distance check. Prefer at least 1 km to every other product, at least 250 m to the nearest missing primary-product centre, and over 5 km to both an available later ship segment and the traced 2018 area. Distances to display values and blanks are capped at 1.5 km. These exploratory criteria leave **65 centres**, including spatial neighbours. **None of the 27** GP sites positive in all nine compact tests survive. Only one of those 27 passes both native-image cutoffs. A later surface segment comes within 340 m of it and the rough 2018 map puts it inside the outline. A blank can itself merit investigation. A failed screen only changes the priority for this particular study of terrain within populated images. A passed screen supplies no proof that a site lacks other coverage.
* [Regional selections](../results/search/atlas.csv) · [GP selections](../results/search/gp_selections.csv) · [Fresh trials](../results/search/precise.csv). Recheck 29 centres from ranking and interim batches using four different scrambles of 4,096 layouts per setting and continuous maximisation on the bilinear bed. At the 33.64943°S GP example near line 23, 3,600 compact fields are fully hidden with a 150 m shift, 104 with a wide field and five compact fields with a second perpendicular survey. The closest 2018 ship chord is 400 m away. The 34.52765°S example near line 18 falls from 3,745 fully obscured in the regional case to zero on both the fitted and ±150 m plan.
* On each cell along a ray the bed is quadratic in fractional distance t. Maximise its excess over the target elevation divided by t at both cell boundaries and any interior maximum. Compare this required rise with the actual rise. The [code](cells.inc) is compiled into the original field evaluator by [precise.py](precise.py). In [3,970 common test layouts](../results/search/analytic_check.csv) across eight older sites the original 1 m stepping changed one full-obstruction decision relative to the continuous calculation. A 0.25 m step changed none. Some individual point decisions still differed.

![Interpreting the Go Phoenix example and a negative control](../results/search/profiles.png)

## Dependence on cutoffs and implementation

Of 14,789 valid study centres in the deep-tow product, eight reached 0.5% in **both** the raised wide-field minimum and the compact two-view test. After the additional map and later survey checks, the two remaining centres were the 17NW and 24NW examples. This intersection was examined **after** seeing them. Repeating the field simulations with 16,384 layouts at all 31 original centres above a looser 0.25% double cutoff retained both at 0.5%. Raising the cutoff to 0.6% leaves 24NW only. At 0.65% neither stays. Lowering the other-product distance requirement to 750 m adds one at the 0.5% cutoff. The exact count depends on exploratory thresholds. Prefer 17NW because it lies closer to both arc references and farther from later tracked ships, and its image texture estimates agree more closely between the two ends. [Paired checks](../results/search/joint.csv) · [Threshold sensitivity](../results/search/joint_limits.csv)

For the primary 17NW calculation, a [separate Python implementation](geodesic_check.py) uses east/north coordinates and inverse WGS84 azimuthal equidistant projection of the rays into the original terrain raster. It reuses the same line designs and fields, samples at no more than 1 m intervals, and obtains the [same 6,458 full obstructions](../results/search/geodesic_check.csv) with no changed full decisions. The number of obstructed points changes by one in 5 of 16,384 trials. Agreement tests numerical geometry only.

## Fitting the southern lines

Use the 8 NW and 6 SE unambiguous normal line labels from [the earlier work](../LINES.md). Use each side separately. Let the perpendicular offset of line n from the pinned reference arc be a + n × s. For each contact constrain this offset to its measured position ± reported range ± an additional allowance. The true side of a reported target is left open. Take equally spaced midpoints 0.01 m apart over 1,600–1,800 m for s, weighted by the length of the admissible intercept interval. Sample uniformly within that interval. This design spreads trials over feasible parameters without claiming that every survey line followed the same spacing. The independent-step interval method in LINES.md is used separately for the possible line labels.

* Omit the contact being predicted. At 150 m extra allowance, median predicted absolute distance differs from the recorded range by at most 150 m on 12/14 contacts, median error 93 m, maximum 480 m. Range is treated as horizontal. These internal checks cannot validate the fitted grid between contacts. [Held-out checks](../results/search/tow_holdout.csv)
* [The tow experiment](../results/search/tow_plan.csv) includes 65 tightly selected examples (a separate set from the 65 retained above). These are shortlisted tow centres, tow centres that passed the extended checks, and fixed examples. Per centre test 8,192 layouts in each of four sets. Rotate up to 5° about the local GA direction. Couple the two adjacent lines with a common lateral shift up to 0, 150 or 300 m. Use source allowance 150 m for the first two and 300 m for the last. Try the larger field at 150 m. The three southern retests above were chosen after seeing these outcomes, with the 17NW example favouring proximity to both arcs and consistent texture estimates. The model does not provide an exact map of lines actually run.
* Shifted ray and shadow results recompute source and target elevations for each candidate viewpoint. In the standard case all 32 target positions are independent coordinates within the same rotated box conditional on the shared layout, sampled by quasi-random sequences. The Sobol scrambles estimate numerical repeatability, not physical uncertainty. The hypothetical added lines are an experiment in whether a different view could matter. They are not recommended tow paths or evidence of work already performed.

## Reproduce

See [environment, source and survey credits](README.md), [line sources](../LINES.md) and [surface track sources](../TRIPS.md). The source sonar and terrain rasters are large. Reuse verified local copies. Adaptations from Geoscience Australia, governments of Australia, Malaysia and the People's Republic of China, 2018, CC BY 4.0. The public maps are illustrative. This is an independent analysis with no new primary navigation records.

Run from the parent folder using Python 3.13 and a C++17 compiler, after the environment setup. The earlier products, including the GP query and public blanks, are versioned. The two full simulation stages can take several hours on a small computer. Cache files in cache/search include batch checkpoints. Use a clean cache if changing model parameters.

```sh
python -m pip install reportlab==5.1.3
python sea.py
python -m search.terrain_grid
python -m search.horizon
python -m search.calibrate
python -m search.shortlist
python -m search.regional
python -m search.gp_layout
python -m search.gp_rank
python -m search.atlas
python -m search.precise
python -m search.thorough
python -m search.joint
python -m search.tow_plan
python -m search.tow_texture
python -m search.alternatives
python -m search.longer
python -m search.height_noise
python -m search.facets
python -m search.geodesic_check
python -m search.replay --extract
python -m search.profile_check
python -m search.ridge_view
python -m search.exports
python -m search.atlas_page cache/search/atlas.html
python -m search.report cache/search/brief.pdf
```

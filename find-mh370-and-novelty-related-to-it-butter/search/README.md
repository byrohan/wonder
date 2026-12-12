# Search audit | experiment log

[Records request](REQUEST.md) · [Regional simulations and 17NW](REGIONAL.md) · [Go Phoenix line Z2L13 and the Q13 request](PHOENIX.md) · [Terrain and image brightness](SHADING.md) · [Two satellite passes](WORLDVIEW.md) · [French imagery and the limits of drift](PLEIADES.md)

All commands are run as Python modules in the parent folder, such as `python -m search.spots`. The code reads the four public files from sea.py. Cached work goes in cache/search. Tables for review go in results/search.

## First test, fixed before scoring

Can a survey-wide image screen recover the *positions* of confirmed wrecks or investigated contacts? The field is in the public 5 m product. The screen will not see labels or positions during scoring. This is algorithmic separation only. The analyst has seen contact examples and their central display values in prior work, including the FE0019 record. There are no hidden test labels provided by a third party.

* A tile is 20 by 20 source pixels, about 100 m across. Require full population with display codes 1 through 255. At offsets of two and four pixels, seek bright or dark extrema relative to both opposing samples, on two orthogonal axes. For each polarity take the largest of the weaker axis contrasts over the two distances. This suppresses simple ramps and straight stripes. Take a spatially spread response by collecting the maximum in each of sixteen 5 by 5 subtiles and using the fourth largest. Equal weights for both polarities combined by maximum, since display inversion is possible.
* Primary score is the ratio (after adding 5 to each response) of this fourth extreme to a local geometric mean in the surrounding 11 by 11 tiles, omitting the centre 3 by 3. Require at least 20 background tiles. Also retain the brightest single extreme and a simple intensity-gradient comparator. Do not replace the primary metric with whichever happens to work best. Test both the origin grid and one displaced ten pixels in each direction.
* Report rank of the maximum response within 150 m against equivalent placements in the same product 2 to 8 km away, matching the number of contributing tiles as closely as possible. Report a broader radius only as a sensitivity test. Use the public release's contact catalogue separately from scoring. FE0019 is the primary known wreck example. Check other wreck identities against published documentation before using them. Do not infer wreck identity from ratings or descriptive resemblance. The contact catalogue also includes rocks and other objects explicitly cleared by the search.
* A pass at the 99th local percentile is only a diagnostic. A technique that fails at the known wreck or also routinely highlights the background cannot identify wreckage. Even passing is insufficient evidence to reverse a professional classification. No position in this research is a confirmed MH370 contact.

Other studies will evaluate terrain occlusion, survey overlap, satellite acquisition and drift, with separate controls. No field likelihood will be assigned unless independently calibrated.

### Result on the known wrecks

Of 13,361,363 full native tiles covering four products (a location may appear in several), none of the four known wreck sites passed the 99th local percentile in the Fugro deep-tow product at 150 m on either grid. Three eligible underwater-vehicle locations also missed. In contrast two of the 36 other investigated tow contacts passed on each grid. Those include unrelated objects and geology. The four contacts are FE0019, HH0009, FE0133 and FE0152 from the [contact layer](https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e), checked against [GA 2022 appendix](https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf#page=11) and [ATSB report](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=236). The second and third references support identity of the first record and the accounts of four wrecks. The last three catalogue descriptions give their wreck numbers. FD0146 is described as nearby rather than as wreck 4 itself. The test uses catalogue points, which may not be at debris centres.

Tile features are computed across the four entire source images, then scored within the test windows alone. The gradient control sums the 760 within-tile neighbour differences and divides by 380, rounded to a byte and divided by two. Shifting the control query by the native sub-tile offset keeps spatial phase similar. Nearby comparison windows overlap, so their ranks are descriptive. If fewer than 100 equal-count controls are available we permit a 20% difference, at least one tile, otherwise leave the test out. The four main tow benchmarks all have exact count matches.

[Local ranks](../results/search/wrecks.csv) · [Summary](../results/search/benchmark.csv). These results rule out trusting **this screen on this public product** for narrowing the search. The original operators examined more detailed records and found the wrecks. Other detectors may perform differently.

## Terrain study protocol

Read local terrain on the native grid. Simulate the fraction of placements of parallel survey lines where an obstruction could interrupt a straight sound path. Reference assumptions are 1,700 m spacing, 1,000 m horizontal reach, 150 m altitude, a return one metre above the bed, lines following the local arc direction. Use 85 phases, not probabilities. Repeat with other altitudes, headings, target heights, spacing, and a slant range limit. A 150 m raster in Web Mercator is roughly 115–130 m on the ground here. The mere presence of a simulated obstruction does not show where any vehicle actually ran. Tests over relief beyond resolved scales are explicit sensitivities.

The first aggregate data indicate higher screen values in the overlap between deep tow and underwater-vehicle displays. Test geographic and relief confounding by comparing local strata, and check whether rotating the model by 90 degrees performs equally well. Carry both the negative results and the successful ones forward. Require an independent minimum of support and resilience to many *line phases*, not one selected-looking ray. This is a regional prioritisation study, not a reconstruction of towfish navigation or detection probabilities.

### Field test specified after the regional terrain screen, before field outcomes

The [reference search](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=98) used an actual shipwreck with mostly low objects. It reported detection of a low 200 × 200 m field on benign bottom. A shipwreck is an imperfect analogue. Primary simulation uses 32 one-metre-high samples in a 200 × 200 m square centred up to 100 m radially from each query, with a common orientation and a common set of survey lines. The denominator is all valid fields. Count strict total geometric obstruction, and separately 26 or more of 32 samples blocked. This latter threshold is a visibility stress scenario only. Neither measures detection probability or a real aircraft debris distribution. Require multiple controls, a secondary line angle, a smoother alternative vehicle altitude and range sensitivity. Compare the original four known shipwreck locations, earlier queries and nearby sites as controls. Investigate *why* the terrain is hard to see, including whether the DEM or survey residuals indicate an artefact. Do not infer unsearched seabed from an obstruction. More than one survey may live in each public product.

The 107 test centres in seeds.csv are selected from one-product sites with full ray support in their 200 m neighbourhood, within a preliminary 25 NM of both reference arcs. They include multiple perspectives and latitude bands. The selections are separated within each selection method, not between methods. H numbers are permanent keys, not ranks. A straight ray has no minimum range here, approximating perfect nadir fill. Reach is normally horizontal. The 1700 m spacing and 1000 m useful range are motivated by the later Fugro plan ([ATSB p. 223](https://www.atsb.gov.au/sites/default/files/media/5773565/operational-search-for-mh370_final_3oct2017.pdf#page=223)). They are common counterfactual geometry throughout, including other operators with different settings, not assertions about particular runs.

### Terrain results and limits

* In [the regional calculation](../results/search/association.csv), 42,238 eligible Fugro deep-tow grid centres met a 10/85 cutoff at the reference orientation. 57.79% had an AUV display value versus 13.32% of other eligible centres. This is expected to some degree since repeat surveys targeted complex terrain. Keeping at least five controls in the same 40 × 40 cell box, slope bin and local relief bin retained 29,363. The [standardised comparison](../results/search/matched.csv) shrank to 58.58% against 52.97%. Turning the line 90° still yielded a 2.55 point difference on its own matched subset. Go Phoenix showed no such directional advantage. Samples are spatially dependent. Neither exercise can calibrate detection.
* The field experiments sweep 1,196,032 placements per layout across 146 locations, including 107 selected centres. The [reference table](../results/search/fields_box.csv) uses four scrambled Sobol replicates of 2048 fields, each with independent uniform dimensions for the line phase, a heading within ±15° of the local arc tangent, field centre within a 100 m disk, rotation and point positions. Both adjacent lines share one layout and they see the same 32 points. A second grid rotated 90° gets an independent phase. For each ray, sample bilinear heights at intervals ≤5 m. No change is made to the underlying DEM resolution. Discard placements without terrain for both grids or either altitude test. Compare counts across the four scrambles for numerical variability only. Observational uncertainty is much greater.
* The envelope increases survey altitude if a floor sample within 1 km along track would otherwise require more than 10% grade to maintain 150 m clearance. The samples are every 50 m. This sensitivity test can put a vehicle unrealistically high. Approximate limits on slant and horizontal reach are separate variants. Additional layouts change spacing (1600/1800), rotation of a second grid (parallel, half-spacing shift), scatter width (80 × 80 or 600 × 200), target heights (5 m, mixed and mostly 25 cm), or site error (350 m disk). See [code](fields.py). A source above the vehicle and behind relief can also be obscured, so the mechanism need not be a trench.
* H003 at 38.36329°S, 88.28979°E is a strong **directional** test. With all 8192 placements valid, all 32 points were blocked in 2438 cases under reference geometry, 371 under the envelope and only 8 when allowing a perpendicular second grid. Extending the field to 600 × 200 m cuts the original 29.76% to 3.75%. An AUV display pixel is just 263.5 m from this point. H010 at 36.4789°S, 90.2126°E changes from 22.34% to 17.79% under the envelope and zero total blocks after a perpendicular grid. It lies 21.68 NM from the GA arc and 19.65 NM from the second arc. The [native check](../results/search/native.csv) found no second product within 1500 m. At H005 near 34.528°S, 93.817°E the corresponding percentages were 22.91, 10.40 and 1.25. Check later survey records here, particularly the 2018 voyage.
* The earlier T1 and T2 contrast candidates, S and N blanks and all 27 sample locations along L1–L3 show zero complete blocks in the reference test. That does not resolve a hardware, track, classification or data release issue. Real alternate passes inside one product can defeat even a high modelled obstruction. Operational teams mapped shadow gaps, excessive altitude and other problems and undertook infill ([ATSB pp. 95–97](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=95)). None of these positions warrants a new underwater search on this evidence alone.
* The [field checks](../results/search/field_checks.csv) include an independent reconstruction for 80 real placements and 16 synthetic ones, plus a step-size test. The tighter half-metre ray test changed the all-blocked result in 2/512 wide fields at H003. That exceeds the precision implied by reporting percentages to two decimal places. Use these numbers for reproduction, not physical precision.

### Run

Use Python 3.13, pip, curl and a C++17 compiler. Run from the parent of this search directory. The first command group fetches and verifies the original four display rasters. It requires about 15 GB free while unpacking. The second group also uses regional bathymetry and additional pinned metadata. Do not unpack duplicate copies in a second directory if disk space is limited.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python sea.py
python -m search.spots
python -m search.benchmark
python -m search.check_spots

python -m search.terrain_grid
python -m search.horizon
python -m search.test_horizon
python -m search.calibrate
python -m search.shortlist
python -m search.fields
python -m search.check_fields
python -m search.support
python -m search.panels
```

Public [Phase 1 bathymetry](https://dev.ecat.ga.gov.au/geonetwork/srv/api/records/d887e71a-71dc-4851-94a9-920f7b7cc7e5) and [Phase 2 sonar visualisation](https://doi.org/10.4225/25/5b0cd3b139def) from Geoscience Australia on behalf of the governments of Australia, Malaysia and the People's Republic of China. Adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). These are independent calculations. The original contributors do not endorse these findings. See [previous audit](../VISIBILITY.md) for data provenance including Pink, Cobalt, Lilani and the surface track records. No raw raster is redistributed.

## Can the public raster recover a distance back to a survey line?

This follow-up was motivated by recurring vertical bands when the mosaics were rotated to run along the arc. The test uses a rise in local texture between two quieter strips, and rewards a similar rise around 1,700 m away. Five development examples C14, C15, C20, C25 and C35 were plotted with their range attributes available. A subsequent internal check uses the remaining aligned catalogue entries with nonzero range and 0 < recorded height < 250 m, subject to usable display values. The code sees no ranges, heights or bearings when estimating the signed offset. Look for absolute offset within 100 m of the published RANGE_CONT and compare with randomly permuting the ranges. Secondary diagnostics use 50/150/250 m. Report all controls. The analyst has seen the catalogue previously. This is not a blinded third party test. The catalogue reports a range, not an independently observed side, and the return may not survive in the processed composite. This test cannot verify the inferred sign. Reject line inference if range matches look no better than permuted controls. Treat the method as exploratory even if the test is positive.

## Expansion beyond selected hotspots

The first 107 sites were picked with single-target information. Widen to all testable centres within the preliminary 25 NM cut that meet a 1% lower bound for the mean phase statistic across the six screens used in shortlist.py, plus a reproducible sample of 2,000 lower-scoring centres for comparison. Use 4,096 layouts each of three kinds, 1 m ray integration and line spacing varying between 1,600 and 1,800 m. The box, the extended field and the box over slightly smoothed bathymetry share the random inputs. Seek sites with little terrain loss to missing values (at least 95% valid in every case), some full obstruction across tests and clear benefit from another view. Give preference to sites that withstand both height and terrain sensitivity, original resolution support in just one product with a margin, both reference arcs and no compelling evidence of later passes. Reassess selected results on fresh layouts. This is exploration, not a coverage or crash probability map.

### Range checks

[Observed](../results/search/offset_test.csv) absolute distance was within 100 m for **13 of 27** scoreable non-development contacts. The median error was 106 m. C42 and C43 did not have adequate deep-tow imagery in the test, so counting both as failures gives 13/29. Against 20,000 random pairings of their range labels the mean was 5.56 hits (seed 7968). Using the survey block for shuffling in a separate run gave 8.91. This is only a descriptive baseline as there can be dependencies within blocks, between nearby sites and across survey periods. C10 is just inside the threshold before rounding. Three 0.8 to 3.2 km windows contributed to the original texture profiles.

* A follow-up [repeated the test](../results/search/offset_checks.csv) on sections 0.4–1.0 km, 0.4–1.6 km and 0.8–2.0 km from the origin on both sides along track. This omits the central 800 m. It gave 17/27 versus 9.65 shuffling ranges only among controls with the same BLOCK_NO. Median absolute error was 73 m. Three errors exceeded 250 m. This uses the same evaluation sites after seeing the initial results. It needs an external test.
* [Offset signs](../results/search/offset_signs.csv) are secondary checks on 14 ordinary numbered paths, not true side labels. Hold one out and bound the nominal line position using other contacts under [R34 assumptions](../LINES.md). For ten the guessed sign is compatible and its opposite ruled out by these assumptions, one shows the reverse (C24), three ambiguous. Five were development examples. The file path need not be the layer ultimately visible in the composite. The end sections disagree by hundreds of metres at several points including H010. No inferred phase replaces the complete sweep in the main field analysis.

### A more specific records request for S

![Southern gap](../results/search/southern_step.png)

Relative to 37.94154°S, 87.82790°E take positive along the local GA arc at 54.31°, positive cross-track to the southeast. Use WGS84 local azimuthal equidistant coordinates. The distance rule suggests a stripe at −317.5 m. [Omitting the centre](../results/search/offsets.csv) gives −312.5 m, about 37.93925°S, 87.82583°E on the same cross-section. The individual ends give −297.5 m and −522.5 m, so ask for a wider region. The −312.5 m position lies 33.210 km NW of the second arc, consistent with the nominal 22NW interval in R34. No sign or vessel identification is established.

* Start with the earlier Wonder R35 southwest edge step and the independently indexed R27 component of 34,228 centres. Estimate a linear background plus one constant step from 80 to 500 m wide by least squares from −700 to +300 m across, leaving 50 m either side. First series is the southwesternmost native blank in each bin. The second uses median display values at +410 to +600 m along minus those at +675 to +825 m. The 10 m bin [fits](../results/search/southern_fits.csv) put the step at −410 to −170 m and the opposite tone change at −440 to −190 m. Centres differ by 25 m. The edge height is 42.8 m. This geometry is consistent with a survey or processing strip intersecting the blank. It does not identify the sensor.
* Sensitivities to bin sizes, half-bin shifts, shorter bands, means and slopes yield centre differences from 15 to 30 m across 72 correlated fits. The northeast position spans −320 to −310 m with [more distant backgrounds](../results/search/southern_background.csv). Without baseline subtraction raw intensity favours a different band in 61/72 choices. Exploring this after looking at the image makes formal discovery significance inappropriate.
* [ATSB pp. 98–99](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=98) describe some 100–150 m wide multibeam data gaps early in the search. For **any single straight** strip 150 m wide, its intersection area is at most width times the largest distance across the gap's planar convex hull (1,404.3 m). The 0.86384 km² public blank therefore has at least 0.65320 km² outside that strip. [Bounds](../results/search/southern_bound.csv) include other widths and headings. This eliminates only the specified narrow-strip explanation in isolation. Neither the nominal width nor the documented issue is attributed to this site.
* Ask for original line segments on 22NW and adjacent lines, SSS, MBES nadir contribution, sub-bottom profiler and reprocessing logs, especially across the 18A/19A handoff. Compare the surveyed and published extents and any replacement coverage. No failure or loss of data at sea is established.

After the terrain steps run the following commands from the same directory. The final command runs the extended study and may take hours. Reruns reuse saved batches. Delete only the generated regional cache if changing the protocol.

```sh
python -m search.stripes
python -m search.phase_est
python -m search.test_offset
python -m search.blank
python -m search.step
python -m search.edgecheck
python -m search.regional
```

# What real drift paths do to the Lexington rain gaps

The carrier group believed the last two days made up for practically all of the water skipped during the July 14–15 squalls. Some modern drift paths can make that work for an individual gap. **Most nearby summer examples move the wrong way or too little.** This tests how much the drift assumption matters. It cannot reconstruct the 1937 ocean, the movement of a raft or the location of the aircraft.

![Displacement tracks for the three missed areas and the fraction entering later flight polygons](buoys.png)

### Repeat

Use Python 3.10+ and curl. Allow roughly half an hour for the first download. The downloader is serial, resumable and throttled, with a cache of about 1 GB. Downloaded data are not in Git. To check the synthetic geometry alone, install the packages and run `python3 check_analogue.py`.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt numcodecs
python3 drift_fetch.py
python3 drifters.py
python3 analogue.py --full
python3 check_analogue.py --real
python3 draw_buoys.py
```

`out/analogue.csv` records every selected start, including exclusions. `python3 analogue.py --read` summarizes that CSV. `GDP_ROOT` can point to an existing cache. The full option computes interval bounds for the wider samples too. Without it the primary sample still gets full bounds.

### Data and sampling

* Credit to Rick Lumpkin and Luca Centurioni (2019), [NOAA Global Drifter Program quality-controlled 6-hour interpolated data from ocean surface drifting buoys](https://doi.org/10.25921/7ntx-z961), NOAA National Centers for Environmental Information. Used the [September 2023 snapshot, public AWS Zarr metadata](https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/experimental/gdp6h_ragged_sep23.zarr/.zmetadata), accessed December 2026. Extracted 150–210°E and 16°S–20°N, 3,771,931 observations over 4,218 IDs in 1979–2023. The program checks the metadata and a per-array SHA-256 over the requested compressed chunks in read order. These are interpolated data, not independent position fixes every six hours.
* Use [the earlier chart digitization](LEXINGTON.md) and its NM grid. For each site and unique ID, take the nearest June, July or August observation within 90 NM of the polygon centroid. Break ties by earliest time. Select before checking any later position. No reselection if a track ends. Require consecutive source indices in the same trajectory, exact six-hour spacing, unchanged drogue status and finite reported coordinate errors at most 0.1° per axis through the final flight, including the next bracketing fix. No joining over gaps. Of 25, 35 and 35 selected starts, one July 15 analogue ends too soon.
* The main comparison uses only buoys retaining a drogue, an underwater drag device centered here at 15 or 15.25 m. This leaves 23, 31 and 31 tracks. The remaining 2, 4 and 3 without drogues are tabulated separately. The three samples span 15, 16 and 13 different years. Thirteen drogued IDs appear at both rain sites, often at different dates. Site counts are neither independent draws nor simultaneous observations. Do not multiply their fractions or treat the results as historical probabilities.
* Assign each gap to the midpoint of its nominal source flight. Move the entire polygon by the buoy's relative displacement from its own starting point, piecewise linearly over the next 128.35, 97.075 or 79.95 hours. There is no trajectory stretching, rotation, calendar matching to 1937 or spatially varying shear within a polygon. For each subsequent flight, translate its chart area back by the displacement, clip to the original gap and union the results so each point counts once. This ignores the actual sweep path and detection range.

### Results

| Site | No overlap at midpoints | ≥90% overlap | ≥90% with +0.30 kt | ≥90% with +0.60 kt | <50% even with optimistic timing and +3 NM |
|---|---:|---:|---:|---:|---:|
| July 13 east | 12/23 | 5/23 | 6/23 | 11/23 | 17/23 |
| July 14 rain | 23/31 | 3/31 | 5/31 | 13/31 | 24/31 |
| July 15 rain | 18/31 | 1/31 | 3/31 | 8/31 | 28/31 |

The extra velocity acts toward 300° for the entire interval. It is a sensitivity test for additional leeway, not a measured or recommended raft coefficient. The last column uses the original tracks without extra velocity. The 90% threshold is my operationalization of the report's description. It is not a Navy detection criterion.

For both rain areas the count reaching 90% survives changing from the optimistic timing with expansion to pessimistic timing with contraction. Successful July 14 IDs are 90549, 9811383 and 9823850 (June 2010 and August 1999). The only July 15 success is 59835 in August 2007. None of the July-only samples reach the threshold for rain (0/13 and 0/10). Reselecting within 45 NM gives 1/14 and 0/12. At 180 NM the counts are 6/81 and 3/73. Removing the season restriction gives 21/126 and 14/82. These are small, seasonally clustered samples. A larger sample is not automatically a closer physical analogue.

### Checks and limits

For each flight the optimistic set is the union of translated polygons over its entire time window. The pessimistic set is the intersection over the same window. Sweep every boundary edge along each linear segment, using the translated complement to compute the intersection. The 3 NM variant then expands the optimistic set and contracts the pessimistic set. This brackets unknown receiving times and a boundary perturbation scenario, not buoy measurement error, source timing or the whole map uncertainty.

The synthetic tests recover the constant-velocity calculation for 7 velocities × 3 gaps × 2 margins. The real-data check independently samples the gap on a 400×400 grid with 41 times per flight plus any slope breaks. It tests a maximal-overlap track and one near 50% for each gap. All six sets of timing comparisons agree to within 0.1 percentage point. Interpolation, modern deployment patterns, climate variability, survey gaps and the difference between subsurface motion and surface windage are much larger uncertainties.

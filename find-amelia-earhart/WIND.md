# What the search ships recorded about the wind

**All four carrier-group logs show more westward wind during the flights than the reconstructed 10 m wind at the ships.** The difference is large enough to change some drift tests of the two areas missed in rain. In all the scenarios below, most nearby summer buoy trajectories still fail to carry 90% of either missed area into later flight polygons. Actual drift and visibility remain unknown.

### Reproduce

Python 3.10 or later and curl. The first two programs run independently of the large buoy archive. The rest use the [R35 public data and conventions](BUOYS.md). Earth coordinates in the wind lookup are interpolated in latitude, longitude and time. Set `OCEAN_ROOT`, `WIND_ROOT` and `GDP_ROOT` to reuse existing caches.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt 'shapely>=2.1' scipy pymupdf numcodecs
python3 search_weather.py
python3 bridge_audit.py
python3 drift_fetch.py
python3 search_leeway.py
python3 check_leeway.py
```

### Comparison at each ship, July 13 to 18 ship time

Use [Jacobson’s hourly weather compilation, PDF pp.31–49](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WEATHER.PDF#page=31) and [field descriptions](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WXEXPLAN.PDF). Read the fixed-width fields using GMT column TIMEZ. Select between July 13 morning flight midpoint (19:57 GMT) and last return at 04:18 GMT July 19. Compare downwind Cartesian components in knots to the [NOAA–CIRES–DOE 20CRv3](https://psl.noaa.gov/data/20thC_Rean/) ensemble mean at the same space and time. Wind origin is measured clockwise from north. The table gives magnitudes and origins of **mean vectors**. The last columns are bridge minus reconstruction.

| Ship | Records | Log kt / from | 20CR kt / from | East difference | North difference |
|---|---:|---:|---:|---:|---:|
| Lexington | 126 | 13.84 / 113° | 7.97 / 102° | −4.97 | +3.71 |
| Lamson | 128 | 10.77 / 105° | 7.84 / 102° | −2.75 | +1.09 |
| Drayton | 126 | 17.10 / 104° | 8.00 / 101° | −8.73 | +2.63 |
| Cushing | 128 | 13.02 / 110° | 8.04 / 101° | −4.37 | +2.83 |

The sample has 508 bridge reports. Reports from nearby ships share weather, and the number of independent weather events is far smaller. Lexington recorded speeds in knots, while destroyer reports use a small set of speeds converted from the Beaufort scale. The log measurement height, conventions, smoothing of the ensemble mean and unresolved squalls can all affect the comparison. At the same ship hour the navigational and weather tables agree within 0.013 NM by construction. Only one nonzero reported visibility is below 7 NM, plus one zero field. Visibility of a distant object does not measure detection of debris.

**Ship motion check.** Regress the two-component residual on vessel velocity over the preceding hour, fitting one scalar and a two-component intercept per ship. A purely apparent wind with correct background would give a coefficient of −1. The fitted values are −0.008, −0.221, −0.216 and −0.365 in table order. Adding the full ship velocity worsens mean vector error for every vessel. Subtracting only the fitted velocity contribution leaves a westward discrepancy on all four. Speeds, course changes and weather are correlated by the choice of flight operations. This test cannot separate all possible biases. The logs should not be used as an exact correction to the grid.

### Replaying the gaps

Keep the 31 June–August drogued trajectories per rain site from [R35](BUOYS.md), including the original quality filters and six-hour interpolation. Integrate a fraction of the wind velocity as extra downwind motion relative to those paths. The fraction is a hypothetical leeway parameter. The water already carries some wind-driven motion, and no specific floating object is assumed. Recompute the union of later flight areas in the frame of the original gap at flight midpoints. Report the number of paths carrying at least 90% of the gap into that union.

| Wind source | July 14 at 0, 1, 2, 3, 4, 5% | July 15 at 0, 1, 2, 3, 4, 5% |
|---|---|---|
| 20CRv3 at the gap centroid | 3, 3, 3, 3, 3, 6 | 1, 1, 2, 3, 3, 5 |
| Lexington bridge series | 3, 4, 4, 8, 9, 7 | 1, 2, 3, 6, 7, 6 |
| Average of four bridge vectors | 3, 3, 4, 8, 7, 6 | 1, 2, 3, 5, 6, 5 |
| Closest of the four to centroid at each time | 3, 4, 5, 10, 11, 12 | 1, 2, 3, 6, 7, 6 |
| Grid at centroid + Lexington residual | 3, 3, 4, 8, 7, 6 | 1, 2, 3, 6, 7, 6 |
| Fixed 15 kt toward 300° for comparison | 3, 4, 5, 11, 13, 13 | 1, 2, 3, 6, 8, 8 |

Do not expect monotonic counts. Faster drift can take an object out of a flight area before the flight. At 3% leeway, using Lexington in place of 20CR adds five July 14 and three July 15 successes with no losses. At 2%, the extra displacement in NM for July 14 is (−16.4, +2.0) with the grid or (−28.2, +9.2) with Lexington. July 15 gives (−14.2, +3.2) or (−25.0, +7.6). The gap centroids are typically far from the ships. Median distances from Lexington are 188 and 125 NM respectively. Even within 120 NM of each centroid the pooled ship reports average 5.66 and 6.68 kt more westward wind, based on 99 and 129 readings. These subsets overlap.

Interpolated bridge series have at most three-hour gaps. The main run uses five-minute trapezoids, storing extra motion at each six-hour buoy point. `check_leeway.py` integrates again at one-minute resolution or finer and interpolates the extra displacement directly at each flight midpoint. The 3% counts for both rain sites using the grid, Lexington and the fleet average agree with the main run. The July 13 eastern polygon has one borderline Lexington classification that flips from below threshold to above it at 3% (5 to 6 of 23). The fixed-direction control agrees with the original velocity-shift code to less than 0.00001 percentage point. This is a numerical check, not a calibration to 1937 surface drift.

### Pilot matching on the weather, 1991–2007

Would selecting modern tracks with winds more like those in 1937 change the result? The small sample gives **opposite indications depending on the historical wind source**.

I completed 13 modern year pairs of 20CRv3 wind subsets in chronological order within the session. This is a partial sample through 2007. Later starts, including a July 14 success in 2010, are missing here. The main comparisons above include all R35 tracks. Use the existing ship and buoy caches, or run the entire sequence above first, then run `python3 match_wind.py`. The additional NOAA requests are serial and resumable and can take over an hour. This produces `out/match-2007.csv`. Data array digests are in `winds.sha256`. For an extension through 2015 use `--through 2015`. Later arrays are not in the checked manifest. 20CRv3 ends in 2015.

For each eligible summer start in the period, compare east and north wind components every three hours from that start to the last three-hour point within the replay. Rank by the square root of the mean squared vector difference. Use the modern model at the fixed start point and the 1937 model at the fixed gap centroid, matching elapsed times. Separately substitute the carrier’s interpolated historical wind series. Use the closest third by wind match, rounding up. No drift outcome enters that calculation. Report the number of trajectories carrying at least 90% of the gap into subsequent midpoint flight areas with no added leeway.

| Area | All early-year starts | Five closest to reconstructed winds | Five closest to carrier winds |
|---|---:|---:|---:|
| July 13 east | 5/15 | 3/5 | 3/5 |
| July 14 rain | 2/15 | 0/5 | 2/5 |
| July 15 rain | 1/14 | 0/5 | 1/5 |

Both July 14 qualifying tracks are from August 1999 and the only qualifying July 15 track is from August 2007. With the model as historical target, the July 14 successes rank ninth and tenth, the July 15 success sixth. Against the carrier series they rank second, third and first respectively. Changing to the difference of mean vectors or sampling modern wind along the drifter instead of at a fixed point leaves the counts against the model unchanged. Adding 3% of the Lexington wind for leeway makes the last two rows 1/5 and 1/5 for matching the model, 3/5 and 2/5 for matching the carrier. The carrier often lay far from the centroids. Neither ranking is a proxy for measured currents in 1937. These few shared years do not support a strong inference.

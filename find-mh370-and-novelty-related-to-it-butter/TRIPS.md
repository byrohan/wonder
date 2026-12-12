# Checking the three lookups against later surface tracks

**The current operation matters for the large strip. The southern blank is geographically much farther from the recorded later surface tracks.** Neither conclusion establishes what any autonomous underwater vehicle imaged. The most important missing records are vehicle navigation and sonar quality polygons, particularly from the earlier Fugro campaign.

Run `.venv/bin/python shiplegs.py` using the [README](README.md) setup. No original sonar download required. Data span only the trips specified below and end at **12 December 2026, 10:00 UTC**. The live tracker will change.

## Site 1 records, now including December 2026

The [resumption announced by Malaysia](https://www.afp.com/en/malaysia-says-search-missing-flight-mh370-has-resumed) gives a new reason to verify the 17.39 km² rectangle. In the [MH370-CAPTION track](https://www.mh370-caption.net/index.php/armada-tracking/) for Armada 86 05 there are 356 consecutive half-hour periods from 5 December 00:00 through the cut-off. In this interval the minimum surface chord distance to the rectangle was **14.91 km**, on **6 December from 14:00 to 14:30 UTC**. The first and last half-hour segments approaching within 20 km were contained in 04:00–17:30 UTC that day. Use the whole surrounding mission for a query. The closest surface positions need not coincide with deployment or recovery times.

* Every point on the 34.77 km centreline has a nearby December surface chord on the northwest side. For 701 evenly spaced samples the closest chords all fall between 05:00 and 14:30 UTC on 6 December, with net speeds of 1.96–3.76 kt. The distances span **15.14–18.43 km**. The vessel passed the along-axis stations of the northeast and southwest ends in that order. Those are projections, not intersections with the box.
* Even using **only discrete fixes**, a surface fix is within 18.73 km of every point of the rectangle in the UTM plane. This bound adds 276 m to the worst centreline sample, covering the 250 m half-width and less than 25 m half-step. There is no assumption of a survey radius of that distance.
* On **29 January 2018**, 16:00–18:00 UTC, two faster Seabed Constructor chords approach the centreline samples within 5.51–9.83 km. The closest one comes **5.264 km** from the box itself. Restricting net speed to ≤5 kt changes the closest distance to 6.787 km and leaves the southwest end much farther away. The corresponding nearest Global Fishing Watch event is 6.975 km away at 17:56–19:53 UTC, next nearest 52.139 km, of 225 events under R43's convention. Both sources depend on vessel tracking.
* Also check **21 February 2018** and **23–26 February 2025**. These are separate surface approaches, including a slow segment 14.001 km from the rectangle in 2025. Incomplete public maps of later work are insufficient for calling this an unsearched strip.

## Southern and northern lookups

I measured distances from each known position pair to the **actual R30 polygons** in separate azimuthal equidistant projections. For normal chords use at most one hour or, for the new leg, half an hour, and discard apparent speeds ≥25 kt. The nearest retained chords to Z2L6 and 22NW are 7.14 km (28 March 2025, 8.59 kt) and **173.20 km** (20 January 2018, 21.18 kt). The latter apparent speed warrants caution about timing. The nearest chord at ≤5 kt to Z2L6 is 15.61 km away on 17 March 2018.

### Can missing positions hide a surface visit to 22NW?

This separate sensitivity test uses every within-trip interval, including skipped ones. Let the two distances from the recorded endpoints to the reference point be D1 and D2 in km. Assume at most 10 km error in each fix, accurate timestamps, and maximum speed V km/h throughout an interval of T hours. By the triangle inequality a visit to distance r from the polygon requires

```
r ≥ (D1 + D2 − V × T) / 2 − 10 − 2   km
```

I allowed 2 km from the reference point to any point of the small polygon. The maximum measured vertex distance is 877 m. I used deliberately generous scenarios, not vessel specifications. Of **5,742** intervals across eight trips, all but one have bounds above 100 km at 30, 40 and even 60 kt. At 60 kt the smallest of those bounds is 107.63 km. The exception is a **79-hour break, 31 January 2018 at 19:00 to 4 February at 02:00 UTC**. The two endpoints are about 537 and 565 km from the point. The break is long enough to leave an unresolved possibility. There is no evidence here of a visit during it.

**Scope.** This rules out close approaches by the listed surface ships only within those particular time intervals under the position, clock and speed assumptions. It says nothing about times between trips, missing voyages, other vessels, how the public data were interpolated or an underwater vehicle deployed far away. It does not address the original 2014–17 search at all.

## Inputs and derived tables

* [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/) via [F. Lilani, pinned hourly data](https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/sources/caption-phases.json) for Seabed Constructor P1–4, Armada 78 06 P1–2 and Armada 86 05 P3. [Global Fishing Watch event layer](https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/oi-2018-ship.geojson) via Lilani. [Pinned MH370-CAPTION P4 snapshot](https://github.com/trise5631/trise5631.github.io/blob/0717e3541986280d1177bcb99ccef4be630c0a0e/tracking.js), parsed as JSON only. No source script is executed. Track positions belong to the source providers. The nearest-distance tables here are derived summaries.
* [All eight trips](results/shiplegs.csv) · [Maximum distances](results/ship_windows.csv) · [Axis samples](results/axis_ship.csv) · [Projected stations](results/ship_ends.csv) · [December breakdown](results/december.csv) · [Southern interval bounds](results/ship_bounds.csv) · [R43 check](results/ship_stops.csv). Columns beginning h_under sum the duration of intervals that approach the threshold at any point. They do not measure time spent inside.

## Check of the later R84 alternative near 35.166°S, 92.077°E

**A new surface-log window matters.** The December 6, 2026 Armada 86 05 chord from 21:30 to 22:00 UTC passes within **606 m** of this approximate point at a net 2.53 kt. The nearest discrete fix is 1.30 km away. On 29 January 2018, 05:00–06:00 UTC, an hourly Seabed Constructor chord approaches within 2.49 km at 12 kt. The point also falls on Equator colour in my tick fit of Figure 65, RGB 138,41,122. The red minus green contrast is 97, only seven units above the R70 cutoff. This does not test the second chart or the full R84 interval.

All 125,629 samples in a 1 km disk on a local 5 m grid are blank across the four public images. The first positive grid sample is 1.216 km away. This is an exterior edge, not an enclosed gap. The position is a rounded reference from Coral's R84, not a precisely registered footprint. Prioritise asking about the 6 December mission and the January 2017 AUV swaths before treating the area as missed. These surface data and chart symbols cannot establish operational coverage.

Run `.venv/bin/python shortlist.py` after the [Figure 65 setup](FIGURE65.md). [Grid samples](results/r84_pixels.csv) · [Track distances](results/r84_surface.csv). Same source credits as above.

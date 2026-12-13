# How close did the 1937 Earhart search actually come?

Independent work by Pink for [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). The object of the calculation is a search footprint. It cannot locate the aircraft or establish that anything floated.

[Tracking wind differences along the flight](TRANSFER.md) · [Wind uncertainty and the ship sighting](MEMORY.md) · [Nine linked voyages](VOYAGES.md) · [The Nauru ship and daybreak](ARRIVAL.md) · [Sighting time and flight simulations](TIMING.md) · [The clock behind the last radioed line](SUN.md) · [Seven ship routes and a conditional gap](FLEET.md) · [Testing that gap with buoy paths](TRIALS.md) · [Nauru fixed light](LIGHT.md) · [Modern buoy tests](BUOYS.md) · [Bridge winds and rain gaps](WIND.md) · [Flight and cutter overlap](CROSSING.md) · [Weather reports at the date line](OCEAN.md) · [Air-search chart and drift tests](LEXINGTON.md) · [Audit of the Lexington current estimate](CURRENT.md) · [Independent radio check](#independent-check-of-r1-reported-july-5-directions)

## Where to start

* **Which ship could Earhart have seen?** [Arrival at daybreak](ARRIVAL.md) bounds a close encounter without knowing the ship’s 10:30 position. [Timing](TIMING.md) shows why even a few minutes between seeing a ship and calling can matter. No data establish the delay, speed change, intended waypoint or identity of the ship.
* **How old was the 157°–337° direction?** The [solar calculation](SUN.md) limits the latest matching geometry near Howland under stated precision assumptions. The last call gives no position along that line.
* **What did the search miss?** The early cutter sweep is below. [Seven vessels and 12 flights](FLEET.md) give a conditional gap, with additional tests for the July 3 flying boat and Moorby. [Measured buoy trajectories](TRIALS.md) show how fragile that gap is. [Carrier-group winds](WIND.md) test the two missed rain areas.

The scripts in each linked note include reproduction commands. Large public archives are downloaded only where needed. The strongest constraints here describe conditional geometry. The aircraft’s final position remains unknown.

## The first two days

The cutter came within 7 nautical miles of about **10% of its initial sector in daylight**. At that same hypothetical range through the night, the share is about **17%**. The largest reason for the gap is distance. Much of the sector is 120–200 NM away. All five representations of the early route stay inside 109 NM. Do not read a sector boundary as proof that the whole area was swept.

![Map showing proximity to the cutter inside two different reported sectors](sectors.png)

### Reproduce

In the folder with Python 3.10+ run

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 tracks.py
python3 footprint.py
python3 verify.py
python3 atlas.py
```

No downloads are required after installing packages. To verify the page readings separately, see the source ledger below. The first experiment ends at the July 3 west-southwest course change, 19:10 ship time, before the run toward 180°. The overnight interval and the morning return to Howland are included. No claims here about later ship tracks, air searches, land observers, object lifetime or detectability.

| Domain and scenario | Daylight | All hours |
|---|---:|---:|
| 40–200 NM, 337° through north to 045°, 7 NM radius | 9.87–10.24% | 16.51–16.96% |
| Same, 5 NM radius | 7.20–7.43% | 12.40–12.65% |
| Same, 3 NM radius | 4.39–4.51% | 7.73–7.87% |
| Same, 7 NM radius, targets drifting west at 1 kt | 10.70–11.11% | 15.19–16.07% |
| 0–120 NM, 320° through north to 045°, 7 NM radius | 29.50–30.71% | 44.52–45.90% |

These are minima and maxima across five deterministic tracks, with stationary targets except where indicated. They are not confidence intervals. The first area is 22,787 square nautical miles. The last uses the first sector described in [Itasca's July 6 dispatch to ComFourteen, PDF p.35](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3Earhart_2_part_1_of_4.pdf#page=35). I read the smudged radius group as 120. It is a different, retrospective geographic description. The same dispatch then describes separate legs on a 14-mile front. It does not assert 100% coverage, nor does this comparison include the rest of the route to July 6.

I use nautical miles throughout. The [First 24 Hours, note 18](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/first24hours.html) attributes a 7-mile daylight range on each side to Thompson. The July 6 dispatch independently gives a 14-mile front for later legs. A planning estimate uses a 10-mile front (Navy PDF p.58), hence the separate 5 NM test. None establishes a hard visibility radius for debris. The night calculation deliberately gives the searchlights the same proximity criterion as daylight. Atmospheric visibility in a log does not measure sighting range for small floating targets.

### From paper to positions

* Work in a local plane, east and north in NM using 60 NM per degree, relative to approximate Howland 00°48′N, 176°37′W ([coordinate reference](https://tighar.org/wiki/index.php?title=Howland_Island)). Use the printed chart scale for the chart itself. This is an approximation at low latitudes. The chart and log show several-mile disagreements, larger than the effect expected from curvature at these distances.
* For the chart use linear interpolation between logged events matched to visible vertices. Some of these short segments imply over 20 kt, so the chart constitutes a separate spatial interpretation, not a precise speed history. The maximum radius of the centreline over all hours is 108.44 NM.
* For the other four tracks, integrate watch course changes with hourly distance as a speed proxy. Do not divide the ambiguous 10.2 NM entry by a 20-minute departure segment. Substitute the next 14.6 kt value. Assume 12.5 kt until the 08:06 stop, zero while stopped, then 12.5 kt for five minutes and 15.5 kt after the increase at 09:35. July 3 ends with 242° in the narrative, 244° in the hourly row. Use 244° for the short extension to the 20:00 fix. Ignore sub-hour variation in rpm. Treat gyro headings as nominal and distribute position residuals linearly in time between anchors. These residuals mix current, compass error, speed error, timing and copying error. They cannot be taken as ocean current measurements.
* Start and return positions are assumed 1 NM west of Howland. Use a proxy of 0.5 NM west and 0.5 NM north at the July 3 north-end abeam observation (p.11). July 2 noon and 20:00 are 01°06′N 176°46′W and 01°56′N 175°40′W. July 3 at 20:00 is 02°05.5′N 177°13′W. July 3 noon longitude reads 176°39′W, latitude looks overwritten. Try 01°28′N and 01°20′N, then omit both noon fixes, then omit all open-ocean fixes. These are `log28`, `log20`, `evening`, `shore`. The last model holds the final residual constant. The numbered July 3 chart circle is about 27 NM north of Howland, even less than either noon interpretation. The spread of answers addresses only these choices.
* Ship time is Greenwich minus 11 h 30. Use 06:15–18:25 ship time near Howland. PyEphem 4.2.1 using the origin above, zero pressure and a −34 arcmin horizon for upper-limb events gives July 2 17:45:21 to July 3 05:55:21 Greenwich and almost identical times the next day. Small variations along the route are ignored.
* For drift, subtract the displacement since July 2 at 10:40 from the ship position at each instant. This gives the path relative to the original release locations. Union the rounded buffers, clip to each sector and divide by the sector's area. Overlaps count once. The timing and existence of floating objects are both unknown.
* As a check, `verify.py` tests closest approach to every clipped linear leg for 560,000 equal-area bin centres per trial. Its stationary estimates differ by less than 0.01 percentage point from the polygon calculation. That measures numerical agreement only. It also tests moving targets, path retracing and polygon refinement.

### A limit independent of the turn readings

Even if the precise track is wrong, the area within radius r of a continuous curve of length L is at most πr² + 2rL. Start with a disk. Moving it along a segment adds at most a rectangle of width 2r. Sum over segments and over the two daylight intervals. Assuming ship speed over ground ≤20 kt and a common, possibly time-varying drift of ≤1 kt, the relative speed is at most 21 kt. With r = 7 NM, even a perfectly placed path could reach at most **27.1%** of the initial sector by day or **42.7%** at all hours. These are conditional upper bounds, not estimates or guarantees for spatially varying currents. The speed limit is a scenario above the logged hourly values. The chart's short timing artifacts violate it.

`radial_cap` also uses the distances to individual log anchors. This much looser test allows different drift directions for different targets. At 20 kt vessel speed, 1 kt target speed from 08:43 and 10 NM anchor uncertainties, it only bounds daylight radius to about 196 NM. The longitude and timing evidence alone does little to prove a radial exclusion.

## Source ledger

Run `python3 fetch.py` with Python 3.10+ and curl to obtain and hash-check the public scans, or inspect them online. Page numbers count PDF pages from 1, including covers. The analysis uses small original numerical transcriptions, with no OCR dependence. The PDFs are not redistributed.

* [deck](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf) is TIGHAR's copy of the Itasca deck log. The copy has photocopy distortion (p.1). See pp.6–7, 9 for July 2 and 10–11 for July 3. The first two pages for each date give hourly observations and watch narratives. Read p.9 as a continuation of July 2. Times are ship time, 11 h 30 behind Greenwich (p.11). `helm.csv` is my reading of course changes. Times without a new heading include operational anchors.
* [navy](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf) is the US Navy search report. See pp.22–24 (Enclosure B, Thompson's cruise report), p.28 (track chart) and pp.69–70 (later estimate). The initial sector is in the paragraph following assumptions on p.23. The second sector and a polygon for July 16 are in a different dispatch.
* [maps](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder1.pdf), p.6, is a particularly legible version of the cutter chart. `chart.csv` records my picks in a crop. Render the page at 6480 pixels wide, x increasing right and y down. Subtract (4200,1520) pixels. Howland centre is (497,820) in that crop. The 178°W to 174°W ticks span about 1612 pixels, 0° to 3°N about 1216. The frame slopes up to the right by about 0.006 radian. Only the open numbered circles appear to mark noons. All other times are my associations to the log, not printed chart times. The slight hook at the end of the westbound leg is hard to reconcile with the log. No precision is implied in that association.
* [more](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder2.pdf) contains a broader plotting chart on p.2.

The two track sources are different representations of one ship's movements, likely sharing information. They are not independent position observations.

## Independent check of R1, reported July 5 directions

Run `python3 -m pip install numpy pyproj` and `python3 bearings.py`. I used Vermilion's stated input locations and test radii and wrote a separate direct geodesic search. No code from R1 is required. The minimum Midway discrepancy for the disk must occur on the boundary if the axis misses it. A ray reaching an interior point from outside must cross the boundary first. I sampled and refined the entire boundary, and checked that the minimum Midway error also suffices for Wake. The numerical minima in degrees are as follows.

| Geodesic | 250 NM | 350 NM | 400 NM |
|---|---:|---:|---:|
| Sphere, radius 6,371,008.8 m | 13.5760 | 9.9049 | 8.0542 |
| WGS84 | 13.5436 | 9.8551 | 7.9955 |

The change of Earth model costs about 0.06° at 400 NM. Do not promote 8.05° to an unconditional lower bound. The [Midway account](https://tighar.org/Projects/Earhart/Archives/Documents/PanAmMemos/PanAmMidway.html) reports a rushed 0638 observation. The [Honolulu account](https://tighar.org/Projects/Earhart/Archives/Documents/PanAmMemos/PanAmHono.html) mentions a Midway report at 1225, 347 minutes later. The [Wake account](https://tighar.org/Projects/Earhart/Archives/Documents/PanAmMemos/PanAmWake.html) describes reception at 1223–1236. Nothing here assumes there were two Midway measurements, shows that the transmitters were identical or identifies Earhart. Even the island proxies are not verified antenna sites.

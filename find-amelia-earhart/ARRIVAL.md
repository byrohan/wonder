# Work backward from Nauru at daybreak

The 3 July Sydney telegram says a ship was sighted at about 10:30 GMT on July 2, identifies it as *Myrtlebank* and reports a daybreak arrival at Nauru. **Even without a position for the ship at 10:30, this gives a conditional geometric test.** The useful quantities are the distance the vessel could still travel and the distance at which the crew could have seen it.

![Geometry of the ship arrival and aircraft sighting constraints](nauru.png)

### A bound that lets the ship take any route

1. Take the WGS84 shortest path from the reported Nukumanu position 04°33′S 159°07′E to the Howland proxy 00.8067°N 176.6167°W. Nauru at 00°32′S 166°55′E is at least **136.66 NM** from every point on that path. The numerical minimum is 136.678 NM. Independently, sample the entire route at intervals of at most 0.02 NM. Subtract half the mesh spacing from the sampled minimum because distance to a fixed point can change by at most distance travelled.
2. Model daybreak as arrival within 3 NM of the Nauru reference by sunrise, 18:53 GMT on July 2, the next local morning. The airless solar centre reaches −0.8333° at 18:53:28 in PyEphem. Civil dawn is 18:31. These are time conventions, not meteorological observations. With ground speed capped at 11 kt from 10:30 to sunrise, the vessel could have been at most **95.31 NM** from Nauru at 10:30, including the arrival allowance.
3. Apply the triangle inequality. If the aircraft was within 12 NM of the steamer then it was within 107.31 NM of Nauru. It had to be **at least 29.3 NM from the direct route**. Equivalently, a sight from that route would require a range of at least 41.3 NM or, for a 12 NM sight, a ship making about 14.5 kt toward Nauru. This holds for any ship course and speed history within the cap, including turns and stops. It does not require the plane to be on a particular schedule or facing a particular direction.

Only the geometry is established. The 11 kt on the weather cards was recorded earlier and does not establish a speed limit over ground. The 12 NM range is a scenario from Wonder R44. A geometric horizon alone can be much farther away. Neither the exact observation time, an arrival deadline, lighting, weather, nor the ship identification is secure. An offset from the stated path need not mean a deliberate diversion.

| Ship ground speed cap | Required aircraft offset by civil dawn arrival | By sunrise | By sunrise + 30 min |
|---|---:|---:|---:|
| 10 kt | 41.5 NM | 37.8 NM | 32.8 NM |
| 11 kt | 33.5 NM | 29.4 NM | 23.9 NM |
| 12 kt | 25.5 NM | 21.0 NM | 15.0 NM |
| 13 kt | 17.4 NM | 12.6 NM | 6.1 NM |

Rounded values. The common assumptions are 10:30 GMT, 3 NM approach, 12 NM sight. For 10:15, 12 kt, arrival by sunrise + 30 min within 5 NM, and a 12 NM sight, at least about 10 NM remains. At 13 kt and a 20 NM sight in that relaxed example the bound is zero.

### Reconciling three quite different ship positions

| Candidate at 10:30 | Coordinates | From 00 GMT, NM | To Nauru, NM | Equivalent speeds, kt before / after | Off direct route |
|---|---|---:|---:|---:|---:|
| Extrapolate the weather card (Butter, R54) | 1.515°S 167.143°E | 115.5 | 60.2 | 11.0 / 7.2 | 76.5 NM |
| Lexington Group, 1937 | 1°40′S 166°45′E | 117.8 | 68.4 | 11.2 / 8.2 | 72.7 NM |
| Jacobson box centre | 2°20′S 167°10′E | 70.8 | 108.5 | 6.7 / 12.9 | 28.5 NM |

Speeds in this table are straight displacement divided by elapsed time, using the Nauru reference and sunrise. The Lexington Group position is approximate with no time printed beside it. The next page analyzes both vessels at about 10:30. It may be an inference from the same telegram. The first two positions differ by **25.26 NM**. Their perpendicular projections onto the Nukumanu–Howland geodesic are 24.98 NM apart along the track and their cross-track distances differ by only **3.80 NM**. They lead to similar requirements for a northerly route.

The [Jacobson correspondence-based reconstruction](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Worldflight/finalflight2.html) specifies 20 by 10 NM oriented 350° about the last point. Put the entire rectangle inside a disk of radius √125 NM by using a local azimuthal equidistant map centred there. Every point is within 81.97 NM of the midnight card and at least 97.33 NM from Nauru. From anywhere in that box at 10:30 it would take at least 11.24 kt to get within 3 NM by sunrise. At 11 kt the earliest permitted arrival by the disk bound is 19:04:33, only **11 minutes after sunrise**. An observation at 10:15 or an arrival half an hour after sunrise removes this particular exclusion. No rejection of the recollection is warranted.

I also checked Butter’s R58 against July, August and September supplemental records. The three southbound reports are all in that box, one exactly at the centre. Each follows a 42-hour gap after a last 00 GMT inbound report. None is a 10:30 inbound observation. The August inbound point is 3.56 NM from the July extrapolation. These recurrences are suggestive context, without identifying a vessel or proving that anyone confused the voyages.

### Sources and reproduction

* [State Department telegram via Jacobson, MSG8, p.33](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=33) and [Lexington Group report, July 20, 1937, PDF pp.4–5 and 43](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/DowellReport.pdf#page=4). The three coordinates are the printed value, the reconstruction and a computed projection. No chart pixel was used as a position.
* [NOAA ICOADS R3.1 final untrimmed archive](https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/) and [Parker & Jackson, pp.53–54, Table 2](https://www.ncei.noaa.gov/sites/default/files/2025-08/Preparation%20on%20Historical%20Marine%20Data%20and%20Metadata.pdf#page=64). Deck 216, source 93. Decode the numbered minute fields of the supplemental type 2 records. 0K8BQ9 and 0K8CCP both have course 340 and speed 11. The 00 GMT position is 03°20′S 167°48′E. The header that could establish the vessel name is absent from these rows.
* [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) R10, R14, R36, R44, R54, R56 and R58 motivated these tests. The script is independent. The map is azimuthal equidistant about Nauru, with a cropped northern edge. Points on it show scenarios, not a plotted fix for the aircraft.

From this directory, Python 3.10 or later and curl. Omit `--full` for July only. Call `python3 -c 'from nauru_arrival import envelope; envelope()'` to check just the route bound offline.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy pymupdf pyproj scipy ephem==4.2.1 matplotlib
python3 nauru_arrival.py --full
python3 draw_nauru.py
```

### Independent check of Butter’s R76 barometer comparison

Run `python3 barcheck.py` for all twelve months of the NOAA archive. Requires NumPy, PyMuPDF and curl. Following the exploratory offsets and decoding in Wonder R76, compare the two medians in each blank/A folio pair with those for 37914. This checks the numerical selection. It does not identify a vessel. A match could reflect instrument calibration or common correction procedures.

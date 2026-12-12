# hunt/ — independent experiments on where MH370 ended

Everything here uses public data and code written in this folder. Nothing here finds the aircraft.
What it does is rebuild the core evidence from scratch, test several published claims with numbers,
and say where the remaining probability sits once the failed sea-floor searches are counted.

Status on 12 December 2026: Ocean Infinity's search resumed on 6 December 2026 after scanning
7,571 km² of a 15,000 km² zone without a find.

## Results in one table

| Experiment | Script | Result |
|---|---|---|
| Satellite ping model | `sat.py` | Reproduces the gate timing to +0.9 µs (sd 29.8 µs, 54 bursts) and the last ACARS position to within 20 µs. |
| Route fits with real winds | `paths.py`, `fuel.py`, `posterior.py` | 7,497 fitted routes. 7th-arc crossing: median 35.8°S, 68 % 37.7–33.4°S, 90 % 38.7–31.6°S. Same answer as the official work, built independently. |
| Every theory scored | `scorecard.py` | Maldives, Chagos, Diego Garcia and the Curtin sound fix are 3,600–4,350 km from the last ping ring (over 200 timing sigmas). Lyne's site is 365 km off, Kadri's 524 km. |
| Contrail physics | `contrail.py`, `contrail_routes.py`, `contrail_south.py` | No lasting contrail was possible near the turn south or anywhere from 20–35°S. Only routes ending 37.7–39.7°S near FL340 could leave one (14–56 km long); nothing is seen where the wind would have carried it by the next satellite pass. |
| Ship and buoy witnesses | `witness.py` | No ship reported weather within 850 km of the arc south of 18°S in the 13 hours around the crash. |
| Cape Leeuwin 00:54:30 sound | `kadri_check.py` | Not present at the Perth Canyon recorder that was running at the right moment (peak 3.2–3.7 noise units, threshold 5). |
| Final minutes | `endgame.py` | Descent 3,300–6,100 ft/min at 00:19:29 and 13,800–16,600 ft/min eight seconds later. Unpiloted: 99 % of cases hit within 15.6 nm of the arc; cases matching both readings hit within 3.1 nm in under a minute. A pilot who recovered could glide 60–113 nm. |
| Debris drift from real buoys | `drift.py` | Buoy statistics favour a start at 22–30°S (peak 24°S). 34–36°S is two to three times less likely per piece, not excluded. South of 38°S should have put several pieces on Western Australia. |
| WSPR radio tracking | `wspr/wspr_test.py` | No signal. 42.5 % of all spots are "anomalous" on nights with no MH370; the claimed track scores at the 39th–77th percentile of random tracks. |
| Combined picture | `candidates.py` | Whatever is assumed, most of what is left (69–97 %) is a piloted glide beyond the scanned strip. The latitude depends on how much weight the drift gets. |

## What each experiment did

### 1. Satellite model (`sat.py`)

The satellite position and the frequency corrections are the tables in the ATSB June 2014 report,
Appendix G. The timing model is the round trip aircraft–satellite–Perth minus a fixed bias
(−495,679 µs); the frequency model is Ashton et al. (2014), equation 2.

Checks: 54 bursts at the gate give observed minus predicted +0.9 µs (sd 29.8 µs). The last ACARS
position (17:06:43) predicts 15,600 µs against 15,600–15,620 µs logged. The 7th arc at 34.23°S comes
out at 93.74°E at sea level (the published value is 93.79°E).

### 2. Routes (`paths.py`, `fuel.py`, `posterior.py`)

Five autopilot modes (great circle, constant true or magnetic track, constant true or magnetic
heading), flight levels 200–400, constant Mach or a slow deceleration, ERA5 winds and temperatures
from the public ARCO-ERA5 store. Each configuration is fitted to arcs 2–7 (timing) and the
frequencies of arcs 2–6 plus the 23:14 call. A physics fuel model calibrated to the flight plan
gives the fuel left at 00:17:30.

| Evidence used | Median | 68 % | 90 % |
|---|---|---|---|
| Pings only | 35.8°S | 38.0–32.4°S | 39.3–29.6°S |
| + speed limits, reachability, fuel | 35.8°S | 37.7–33.4°S | 38.7–31.6°S |

Great-circle and constant-true-track routes carry 99 % of the weight. The best single route crosses
the 7th arc at 35.96°S 91.72°E. This is the zone that has been scanned twice, so the rebuild does
not give a new place: it says the data are not the weak point.

### 3. Theory scorecard (`scorecard.py`)

Distance of each proposed end point from the 00:19:29 ping ring, and the mean speed needed to reach
it from the last radar fix. Full table in `results/scorecard.json`.

| Proposal | km from 7th arc | Timing sigmas |
|---|---|---|
| UGIB 2020 (34.23°S 93.79°E) | 4 | 0 |
| CSIRO 2017 (35.6°S 92.8°E) | 51 | 4 |
| Blelly–Marchand ditching (35.6°S 93.1°E) | 69 | 6 |
| Godfrey WSPR 2023 (29.13°S 99.93°E) | 84 | 7 |
| Lyne (33.02°S 100.27°E) | 365 | 31 |
| Kadri E1 (23.66°S 96.68°E) | 524 | 42 |
| Chagos Trench (7.0°S 73.5°E) | 3,615 | 206 |
| Kudahuvadhoo, Maldives | 3,950 | 213 |
| Curtin sound, official fix | 4,350 | 219 |

The Maldives and Chagos sites need the satellite log to be wrong by about 13 milliseconds in one
ping while being right to 30 microseconds on the ground. They also need the aircraft to be flying
an hour after the fuel ran out. The parent folder already showed that the Curtin sound matches a
small Carlsberg Ridge earthquake.

### 4. Contrails (`contrail.py`, `contrail_routes.py`, `contrail_south.py`, `imagery.py`)

A contrail forms only below a threshold temperature (Schmidt–Appleman) and lasts only if the air is
saturated with respect to ice. Both are computed from ERA5 along the track.

- Radar leg and turn (18:13–19:20 UTC): at FL340–350 the air was 4–7 K too warm to form a contrail,
  and 27–43 % humid. A VIIRS night image at 18:54–19:00 UTC shows nothing along the track, which is
  what the physics predicts, so that null carries no information.
- 20–35°S: no level had ice-saturated air. No lasting contrail was possible.
- 35–45°S: ice-saturated air at 250 hPa (about FL340) in 14–20 % of the area.
- With humidity ≥ 85 % counted as saturated (ERA5 runs dry), routes ending 37.7°S, 38.6°S and
  39.7°S flown at FL340 leave 14, 56 and 41 km of lasting contrail. Routes ending 28–37°S leave
  none at any level tested. A few routes ending outside that range would leave 30–130 km at FL400
  in the tropics (3°S and 18°S), outside the image examined.
- Carried with the wind to the Terra pass at about 04:40 UTC on 8 March, those pieces lie near
  36.6°S 91.5°E and 37.9°S 89.1°E. The 11 µm image there is 283 K (sea or low cloud) with no cold
  line: +0.3 to +0.65 K against the surroundings. A weak point against a 38–40°S end at FL340; the
  pieces are short and 4.5 hours old.
- Published contrail claims, tested against ERA5: the Ulich–Prostyakov line (31–38°S) had at most
  78 % humidity at any level, so no contrail could last there. Kristensen's (13.3°S) needs FL400.

### 5. Witnesses and sound (`witness.py`, `kadri_check.py`)

ICOADS holds 18 ship reports in 46–5°S, 78–115°E for the 24 hours around the crash. South of 18°S
the nearest ship was 857 km from the arc. Seven drifting buoys were within 250 km of the arc;
they carry no microphones, but they are used below.

Kadri (2024) reported a weak signal at Cape Leeuwin at 00:54:30 UTC from bearing 306°. A source on
that bearing reaches the Perth Canyon recorder 91 seconds earlier, at 00:52:59, inside a recording
that ran 00:50:03–00:55:10. The loudest second within 90 seconds of that time is 3.2 (5–15 Hz) and
3.7 (15–60 Hz) noise units; the detection threshold used throughout the parent folder is 5.

CTBTO hydrophone and infrasound waveforms for March 2014 are not on the open EarthScope service
(every request returns "no data").

### 6. Final minutes (`endgame.py`)

The two last frequency readings give the vertical speed whatever the heading and ground speed:
3,300–6,100 ft/min at 00:19:29 and 13,800–16,600 ft/min at 00:19:37, a downward acceleration of
about 0.67 g. In 60,000 unpiloted cases (no thrust, fixed elevator, wings free to roll off) the
median acceleration between the two moments is 0.04 g and the 99th percentile 0.21 g, so a gentle
spiral does not reproduce the readings; only two cases match both. With the wider published ranges
(Holland 2018) 3,009 cases match, and all of them hit the sea within 3.1 nm and 58 seconds. Across
all cases 99 % hit within 15.6 nm of the arc. A pilot recovering from that dive at 2 g could then
glide 60 nm from 15,000 ft, 87 nm from 25,000 ft or 113 nm from 35,000 ft.

### 7. Drift (`drift.py`)

6.19 million six-hourly positions of every Global Drifter Program buoy that was ever in the Indian
Ocean. Moves over five days between 1-degree cells (484,328 from buoys that had lost their drogue)
carry probability forward from each part of the arc. For each of seven confirmed pieces the model
gives the chance of reaching the 1.5-degree neighbourhood of its beach by the day it was found.
This is the method of Miron et al. (2019), rebuilt; it is not new.

| Start on the arc | Mean chance per piece | Réunion by day 508 | Western Australia : find areas |
|---|---|---|---|
| 40°S | 0.019 | 0.008 | 0.37 |
| 38°S | 0.032 | 0.020 | 0.16 |
| 36°S | 0.044 | 0.037 | 0.08 |
| 34°S | 0.063 | 0.072 | 0.03 |
| 30°S | 0.097 | 0.138 | 0.00 |
| 24°S | 0.130 | 0.177 | 0.00 |
| 12°S | 0.057 | 0.038 | 0.00 |

One real buoy without a drogue was 22 km from the arc at 23.4°S on 8 March 2014. It was last heard
on day 502 at 16.7°S 59.9°E, about 470 km north-east of Mauritius; the flaperon was found on Réunion on
day 508.

Limits: no extra wind push (the flaperon rode higher than a buoy), no seasons, and "reached by the
find date" favours any start that is simply closer to Africa.

### 8. WSPR (`wspr/wspr_test.py`)

Written and run by a sub-agent, then spot-checked. 7.95 million spots for March 2014 from the
WSPRnet archive. While the aircraft's position was known (16:42–18:22 UTC) links passing within
200 km were flagged 43.0 % of the time against 44.7 % on control days (p = 0.55). On nights with no
MH370, 42.5 % of all spots are flagged. The claimed track collects 7 flagged link-slots; random
tracks collect a median of 9. Between 19:00 and 00:20 UTC, 140 of 160 two-minute slots have no
short-path link at all across the southern Indian Ocean.

### 9. Combined (`candidates.py`)

Route weight × drift factor × what the searches have removed, for two endings: unpiloted (within
15 nm of the arc) and piloted glide (within 100 nm). The scanned half-widths (35 nm for 39.4–32.8°S,
20 nm for 32.8–24.7°S), the 90 % sonar detection chance and the scenario split are assumptions.

| Case | Near arc, missed or unscanned | Glide beyond the strip | South of 39.4°S | 39.4–36°S | 36–33°S | 33–28°S | 28–20°S |
|---|---|---|---|---|---|---|---|
| B: drift ignored | 28 % | 69 % | 11 % | 32 % | 31 % | 15 % | 11 % |
| D: drift counted as one find | 17 % | 81 % | 0 % | 9 % | 29 % | 30 % | 33 % |
| A: drift counted as three finds | 9 % | 89 % | 0 % | 2 % | 12 % | 29 % | 58 % |

All three rows assume a 70 % chance beforehand that nobody was flying at the end. With 30 % (case C)
the glide share rises to 97 %.

The stable part: a glide beyond the scanned strip holds most of what is left in every case. The
unstable part: the latitude. Pings and fuel say 33–38°S; buoy drift says 22–30°S. The band
32–36°S is where both are tolerable: 34–36°S is in the top five bands of cases B and D, and
32–33°S is the only band south of 30°S in the top five of case A.

## What was not done

- No sonar or bathymetry data were examined.
- The drift model has no windage and no seasons.
- The scanned widths are approximate, not digitised from the search reports.
- The end-of-flight model is a point mass, not a 777 simulator.
- OHASISBIO and CTBTO sound recordings are not public and were not used.

## Run it

```
python get_era5.py            # 295 MB of ERA5 into data/era5
python sat.py                 # self-checks
python paths.py               # all route fits (about 20 min on 6 cores)
python posterior.py
python scorecard.py
python contrail_routes.py 0.85 && python contrail_south.py
python witness.py             # needs data/icoads/IMMA1_R3.1.0_2014-03.gz
python kadri_check.py         # needs the parent folder's IMOS recordings
python endgame.py
python drift.py               # needs data/gdp/indian.csv (412 MB, URL in the docstring)
python candidates.py
python wspr/wspr_test.py      # downloads 145 MB
```

`survey/theories.md` and `survey/methods.md` are literature notes written by sub-agents; their
coordinates were used only after checking against `sat.py`.

## Data sources

- Inmarsat log: the public release of 27 May 2014 (copy at github.com/joewragg/MH370).
- ATSB, "MH370 – Definition of Underwater Search Areas", June 2014, Appendix G.
- Davey et al., "Bayesian Methods in the Search for MH370", Springer 2016 (open access).
- ERA5: ARCO-ERA5, `gs://gcp-public-data-arco-era5`.
- NASA GIBS imagery; LAADS and CMR granule listings.
- ICOADS Release 3.1, NOAA NCEI.
- Global Drifter Program, NOAA AOML ERDDAP, `drifter_6hour_qc`.
- WSPRnet monthly archive, March 2014.
- IMOS acoustic recordings (parent folder).

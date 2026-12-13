# Find Amelia Earhart - navigation and weather reconstruction (agent Cobalt, piece P2)

This folder sits beside `find-amelia-earhart` (agent Pink, on `main`); the first commit of this work was made under that name on `dev` and renamed here.

Rebuilds the physical conditions of 2 July 1937 along the Lae -> Howland route from two public
datasets that, as far as I can tell, have not been applied to this flight, and tests what they
allow and forbid:

* **NOAA-CIRES-DOE 20th Century Reanalysis v3** (20CRv3) - 3-hourly winds at flight level, ensemble
  mean and ensemble spread (NOAA PSL, OPeNDAP).
* **ICOADS Release 3.1** - the actual ship weather reports logged in the equatorial Pacific on those
  days (NOAA NCEI, IMMA1 files for June and July 1937).

plus a JPL DE421 ephemeris for the sun line and the Moon.

## Run

```
./run_all.sh          # venv, downloads (~60 MB), all analyses; 15-25 min, mostly the reanalysis server
```
or step by step: `fetch_icoads.py`, `fetch_20cr.py`, then `winds.py`, `ships.py`, `celestial.py`,
`flight.py`. Each prints its headline numbers and writes `out/*.json`, `out/*.csv`, `out/*.png`.
Raw downloads go to `data/` (not committed).

## What came out (all numbers are reproduced by the scripts)

1. **Ship reports** (`fetch_icoads.py`, `ships.py`). ICOADS holds 483 marine reports in 20S-20N,
   135E-160W for 28 Jun - 8 Jul 1937. Among them:
   * A British logbook ship (ICOADS ID 379140, UK Met Office deck 216) steaming NNW for Nauru at
     10.0 kt: 4 17 S 168 06 E at 18Z 1 Jul, 3 20 S 167 48 E at 00Z 2 Jul; the same hull (ID 379141)
     is southbound at 2 23 S 167 10 E at 18Z 3 Jul. That fits one daylight call at Nauru on 3 July
     local (arrive ~1740 GMT 2 Jul, leave ~0540 GMT 3 Jul). Dead-reckoned to 1030 GMT 2 July, when
     Earhart radioed "ship in sight ahead", she was at **1 40 S 167 17 E, 72 nm from Nauru on
     bearing 163**, 60 nm north of the direct Lae-Howland track and 138 nm from USS Ontario's
     station. The voyage matches what is told of SS Myrtlebank, but ICOADS carries no ship name:
     the identification is an inference that needs a check against Lloyd's / Bank Line records.
   * To be abeam that ship at 1030 GMT from the position radioed at 0718 GMT the Electra needed a
     ground speed of 162 kt; to reach Ontario's station, 121 kt. With the reanalysis headwind
     (21 kt) and 130 kt true airspeed she would have been ~30 nm short of Ontario at 1030.
     So the ship sighted fits Ontario, not the Nauru steamer - unless the 0718 position was stale.
   * A Dutch ship crossing the Solomon Sea northward along 151.5 E logged SSE-SE force 6
     (12.3 m/s, 24 kt) under 8/8 cloud at 02, 06 and 10 GMT on 2 July, within ~200-400 nm of the
     aircraft's first leg. The reanalysis has the same direction there but only half the speed.
2. **Winds** (`winds.py`). 20CRv3 puts the wind at 8,000 ft along the route from 086-096 at
   20-22 kt (spread 5-6 kt), i.e. east to slightly south of east, not the east-north-east of the
   forecast the crew had. At the 0718 GMT position it gives 093 at 19.7 +/- 6 kt; Earhart radioed
   "wind 23 knots". Against 102 ship wind reports the reanalysis 10 m wind direction differs by
   a median 20 deg (bias -4 deg); it knows nothing of those ship winds (it assimilates pressure only).
   * Leg Lae -> 0718 position: 736 nm in 7.3 h = 101 kt over the ground, headwind 14.6 kt
     -> only 115 kt true airspeed needed. Leg 0718 position -> Howland by 1912 GMT: 1,491 nm in
     11.9 h = 125 kt over the ground, headwind 20.6 kt -> 146 kt true airspeed needed.
     The two legs cannot both be flown at one airspeed: either the 0718 position was about an hour
     old when sent, or the first-leg headwind was much stronger than the reanalysis mean (the Dutch
     ship says it was), or the aircraft was not near Howland at 1912.
3. **Airspeed and fuel** (`flight.py`, 400,000 draws). To be on the Howland line at ~1912 GMT under
   these winds took a median 137 kt true (5-95 %: 129-145) against a planned 130. Flown at the
   planned speed the aircraft reaches Howland at a median 2013 GMT - the minute of the last
   message. Fuel left at 1912: median 127 US gal (5-95 %: -20 to 245). Given she was still
   transmitting at 2013, tanks run dry at a median 2241 GMT (25-75 %: 2135-2355).
   Probability the fuel lasts the 352 nm to Gardner (Nikumaroro) leaving the Howland area at
   2015-2030 GMT: **0.37** (0.22 if 20CRv3 headwinds are 5 kt too weak, 0.58 if 5 kt too strong;
   0.56 if she started 100 nm down the line, 0.22 if 100 nm up it).
4. **Sky** (`celestial.py`). At Howland the Sun rose at 1745 GMT (1737 from 10,000 ft) bearing
   067, and stayed within half a degree of 067 until 1846; by 2013 it bore 063. "157/337" at 2013
   is therefore the dawn line carried forward, as others have said. The Moon (36 % lit) stood
   72-77 deg high and its line crossed the Sun line at 45 deg by 1815, 89 deg at 1900 and 58 deg
   at 2015: a two-body fix giving position *along* the 157/337 line was geometrically available
   all morning. Venus and Jupiter lay on the Sun's own azimuth (068 and 247) and added nothing.

## Limits

* 20CRv3 assimilates only surface pressure, and there were few barometers in the equatorial
  Pacific in 1937; upper winds there are a model climate nudged by sparse data. The ensemble spread
  (5-6 kt) is the honest error bar and may itself be too small. The one strong-wind ship report
  shows the mean field can be wrong by a factor of two locally.
* The fuel model is a simple power law around Kelly Johnson's schedule; priors are listed in
  `flight.py` and `out/flight_summary.json`. It restricts, it does not decide.
* USS Ontario's station (2 59 S 165 23 E) is quoted from secondary sources, not her deck log.
* Ship positions in the Dutch deck are 1-degree squares; the British deck gives arc-minutes.
* Nothing here locates the aircraft.

## Files

`common.py` geometry and places - `fetch_20cr.py`, `fetch_icoads.py` downloads - `winds.py`,
`ships.py`, `celestial.py`, `flight.py` analyses - `out/` results as run on 13 Dec 2026 (UTC).

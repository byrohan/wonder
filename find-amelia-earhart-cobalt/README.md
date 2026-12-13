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

## Where it stands (read this first)

Nothing here locates the aircraft. What the work does establish, with the caveats in each item below:

* **The ship.** A British steamer's logbook in ICOADS, run on at its own logged course 340 and
  11 kt, puts it 60 nm from Nauru at 1030 GMT 2 July, when Nauru heard Earhart say "a ship in sight
  ahead" (item 17; earlier items used 62-72 nm from a cruder run-on). A State Department telegram of 3 July
  relays Nauru naming the ship as the Myrtlebank, "at least 60 miles south of Nauru", arrived at
  daybreak; the logbook ship arrives two to three hours before sunrise (items 1, 8, 13, 17). Newspaper
  shipping notices for the Myrtlebank (left Auckland 24 June, left Nauru 3 July for Lyttelton) match
  the logbook voyage, so the logbook ship is very probably the Myrtlebank (item 16).
* **Timing against geometry.** At steady airspeed a 1030 pass of USS Ontario leaves the aircraft
  about 215 nm short of Howland at 1912 GMT, when she said "we must be on you"; a pass of the steamer
  fits that call (item 9). But the steamer lay 66 nm off the direct track and ordinary ship's lights
  carry about 12 nm at night, so on a direct track Ontario is 25 times the likelier sighting, 139
  times with the corrected steamer position (items 10, 11, 17). A track 60-75 nm south of Nauru,
  9 nm longer, removes the conflict, but only if the navigator
  believed the lighter of the two wind forecasts; Earhart's own "wind 23 knots" suggests he did not
  (item 13 and its stress tests). If the airspeed rose by about 14 kt after 1030 GMT the Ontario
  reading also meets the line on time, with the tanks dry near 2047 GMT against 2213 for the steamer
  reading (item 15). The question is open.
* **Winds.** The reanalysis has the flight-level wind from 086-096 at 20-22 kt, matching her report
  of 23 kt. Three independent observations (Nauru balloon, Ontario's and Itasca's bridge logs) say
  it has 3-4 kt too much northward wind on that day (items 2, 10).
* **Which side of Howland.** Depends on the forecast the navigator trusted and on whether he got a
  star fix: medians run from 78 nm NNW to 20 nm SSE of the island (item 10). With the wind
  corrected and the crew's own wind report, 5-30 nm NNW (item 14).
* **Fuel.** Tanks dry at a median 2224-2400 GMT at steady airspeed; fuel to reach Gardner
  (Nikumaroro) in 29-49 % of draws whichever ship she saw (items 3, 12, 17).

Map: `out/sighting_map.png`.

## Run

```
./run_all.sh          # venv, downloads (~60 MB), all analyses; 15-25 min, mostly the reanalysis server
```
or step by step: `fetch_icoads.py`, `fetch_20cr.py`, `fetch_20cr_v2.py`, then `winds.py`, `ships.py`,
`ships_wide.py`, `celestial.py`, `flight.py`, `winds_crosscheck.py`, and the rest in the order of `run_all.sh`. Each prints its headline numbers and writes `out/*.json`, `out/*.csv`, `out/*.png`.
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

5. **The Nauru ship's whole voyage** (`ships_wide.py`). The same logbook has 37 reports: first at
   18Z 24 June 116 nm north of Auckland (so she sailed about 0630 GMT 24 June at her 10.2 kt), Nauru
   on 3 July local, then south to 40 24 S 174 06 E (west of Cook Strait) by 00Z 14 July. A 1937 New
   Zealand press item, as summarised by a web search (I could not open the page itself: the archive
   blocks scripts), says the Bank Line motor ship Myrtlebank left Auckland for Nauru on 24 June. That
   is the same sailing day; the name is still not confirmed from a primary source.
   The press item is said to put her 45 miles south of Nauru; the logbook dead reckoning gives 72 nm
   at 1030 GMT and 45 nm at about 1310 GMT.
6. **Who was near Howland and Gardner** (`ships_wide.py`). In the first week (2-9 July) ICOADS has no
   report within 300 nm of Howland or of Gardner; the nearest is a Japanese ship 321 nm north-east of
   Howland on 4 July. The US Navy aerological reports (deck 281, 29 of them) trace the carrier group
   in to 56 nm of Howland on 14 July. Nearest to Gardner all month: a British ship 96 nm east,
   northbound, at 20Z 18 July; and a slow (about 4 kt) Japanese vessel 110 nm south on 27 July.
   None of these is evidence about the aircraft; they say who could have seen or heard anything.
7. **Second reanalysis** (`fetch_20cr_v2.py`, `winds_crosscheck.py`). The older 20CR version 2
   (2-degree, different model, observations and sea temperatures) gives headwinds of 15.4 / 19.7 kt
   on the two legs against 14.6 / 20.6 kt, and 090 at 20 kt against 093 at 22 kt for 08-18 GMT.
   The two versions are not fully independent: both are pressure-only reanalyses.
8. **Own-code checks of other agents** (`check_bearings.py`, `check_more.py`): Vermilion's R9, R3, R13, R14, R17 and R21 all reproduce.

9. **Which ship did she see, and what follows** (`sighting_forward.py`, 2,000,000 draws; `sighting.py`).
   Fly from Lae at one steady cruise airspeed (prior 133 +/- 6 kt) through the reanalysis headwinds:
   * Ontario 0-35 nm ahead at 1030 GMT needs 128 kt (5-95 %: 122-135). The aircraft then passes the
     0718 position at 0655 GMT, and reaches the Howland sun line at **2112 GMT** (2054-2136): it is
     215 nm short at 1912 ("we must be on you") and 108 nm short at 2013. Probability of being on
     the line by 1918: 0.
   * The Nauru steamer 0-35 nm ahead (along track) at 1030 GMT needs 136 kt (130-143). The aircraft
     passes the 0718 position at **0612 GMT** (so that position was about 66 minutes old when sent)
     and reaches the Howland line at **1854 GMT** (1836-1912). Probability of being on the line
     between 1854 and 1918: 0.54. It also returns her own "200 miles out" at 1744 and "100 miles
     out" at 1815 (that speed gives 158-198 and about 88 statute miles to run).
   * No draw passes the 0718 position on time (within 15 min) and is also on the Howland line by 1918.
   So the three facts - position as of 0718, Ontario at 1030, at Howland at 1912 - cannot all hold
   at a steady airspeed in these winds. Dropping "the 0718 position was current" leaves a
   self-consistent flight that saw the steamer; keeping it leaves the aircraft 100-200 nm west of
   Howland at the end of the radio record. The strong signals Itasca logged at 1912-2013 favour
   the first reading. This revises the emphasis of my earlier note that the sighting "fits Ontario".
   The Sun set at the 0718 position at 0723 GMT (0730 from 8,000 ft), so that position cannot have
   been a star fix; a daylight sighting of the Nukumanu atoll an hour earlier would explain it.
   Caveats: along-track test only (the steamer lay ~60 nm north of the direct track, the
   reanalysis crosswind pushes north at 4-7 kt); airspeed assumed steady; winds as reconstructed.
   In `sighting.py` the fuel outcome hardly depends on the ship (Gardner reach 0.37 either way).

10. **Two dimensions: which side of Howland, and could she see either ship** (`lateral.py`, 20,000 draws
    per case). The navigator steers for Howland from his believed position, allowing for the wind he
    believes in; the aircraft moves through the reanalysis wind. Where it meets the 157/337 line
    (nm from Howland, + = NNW; 5 / 50 / 95 %):
    * forecast winds, no fix after Nukumanu: -6 / **+78** / +161 (94 % NNW of the island)
    * forecast winds, one star fix 1100-1400 GMT: +3 / **+48** / +99 (96 % NNW; 15 % within 20 nm)
    * forecast winds, one star fix 1600-1700 GMT: -10 / **+14** / +42 (64 % within 20 nm)
    * wind measured at a 1100-1400 fix and used afterwards: -65 / **-15** / +33 (46 % within 20 nm)
    The reconstructed wind blew from 086-096, the forecast said 067: dead reckoning on the forecast
    carries the aircraft north. Only a navigator who had measured the wind ends near or slightly
    south of the island. None of the cases puts more than 20 % of draws beyond 40 nm SSE.
    Sighting geometry at 1030 GMT in the same runs: with the 0718 position current and 128 kt,
    Ontario is a median 48 nm away, 22 deg left of the nose (within 35 nm and 45 deg in 16 % of
    draws). With the position an hour old and 136 kt, the steamer is abeam to the left at 64 nm
    (within 35 nm and 45 deg in 0.4 %) and Ontario is 111 nm behind. So geometry favours Ontario,
    timing (item 9) favours the steamer; seeing the steamer "ahead" needs a track 30-60 nm north
    of the direct one, more than wind drift alone supplies.
    Sensitivity: another agent's comparison with the Nauru pilot balloon (R28, re-run here in
    `check_r28.py`: identical numbers, all inside one ensemble spread) suggests 20CRv3 has about
    3 kt too much northward wind. With that removed the medians become +42 (no fix), +30 (fix
    1100-1400; 86 % NNW, 33 % within 20 nm) and -15 (measured wind, unchanged).
    The answer also depends on which forecast he trusted (another agent's R30, re-run in
    `check_r30.py`): with the forecast radioed after take-off (ESE 25 kt, then E to ENE 20 kt)
    the no-fix median is +55 (second leg ENE), +18 (E by N) or -20 (E), and with one fix +51,
    +26 or +1. A track bent toward Nauru (item 13) changes none of these by more than 3 nm.
    One more caution (`check_r31.py`): USS Ontario's bridge log has the surface wind E 16-20 kt
    at 0800-1000 GMT backing to ENE 20 kt at 1100-1300, where 20CRv3 has 10 kt from 094-101 at
    10 m. If the real wind was nearer ENE, as forecast, the northward drift largely disappears.
    `bridge_logs.py` takes this further with every hourly entry of Ontario (97 h) and Itasca
    (71 h), 30 June - 4 July. Over the whole period the reanalysis is fair: mean wind from 095
    against Ontario's 106, and from 093 against Itasca's 092. But in the hours of the flight
    (00-20 GMT 2 July) both ships log a wind from further north than the reanalysis: Ontario
    081 at 16 kt against 098 at 10, Itasca 068 at 10 against 086 at 12. The reanalysis has 3.7
    and 2.9 kt too much northward component there, the same sign and size as at the Nauru
    balloon (2.9 kt). So for that day the "3 kt less northward" row above is the better
    estimate: a median 30 nm NNW with one fix, not 48. Itasca's log also gives the sky at
    Howland: cloudless until 1430 GMT, then 2-4 tenths of cumulus through the morning, visibility
    20-25 nm, wind east 7-11 kt.

11. **Could she see a ship at night, and which one** (`visibility.py`, `sighting2d.py`). At 1030 GMT
    it was about 2130 local at both ships: Sun 48 deg and Moon 44-46 deg below the horizon. The
    steamer's own log at 18 GMT 1 July and 00 GMT 2 July gives 2/8 cloud and visibility code 99
    (50 km or more), wind east force 3. In that air a 50 cd masthead light reaches the eye's
    threshold at 2-6 nm, 500 cd of deck lights at 6-12 nm, and even a searchlight at 34-45 nm
    (Allard's law; intensities are assumptions). So an unlit-night sighting needs a pass within
    about 12 nm. Sampling when the aircraft was at the Nukumanu position (0530-0718 GMT) and its
    airspeed (133 +/- 7 kt), 380,000 draws: a pass within 12 nm between 1015 and 1115 GMT happens
    for Ontario in 11.6 % of draws and for the steamer in 0.47 % (25 to 1; 32 to 1 at 6 nm; 4 to 1
    at 35 nm). The Ontario draws reach the 157/337 line at a median **2030 GMT** (5-95 %:
    1924-2154), only 4 % of them by 1918. The few steamer draws reach it at 1930 (1835-2042).
    Flights that are on the line by 1918 pass Ontario at a median 15 nm at about 0920 GMT and the
    steamer at a median 55 nm. No steady-airspeed flight satisfies the reported position, a
    1030 sighting of either ship, and "we must be on you" at 1912 together.
    `check_r22.py` re-runs another agent's projection of the steamer onto the track.

12. **Does the ship decide where she ended up?** (`endgame.py`, same draws plus the fuel model.)
    Hardly. Given she was still airborne at 2013 GMT and only then turned SSE down the line, the
    share of draws with fuel to reach Gardner is 0.45 with no sighting condition, 0.29 for flights
    on the line by 1918, 0.45 for the Ontario reading and 0.41-0.42 for the steamer reading. Tanks
    dry at a median 2224 GMT for on-time flights and 2400 GMT for the slower Ontario flights. If
    she ran SSE, the fuel ends a median 220-320 nm from Howland, in open water short of Gardner
    (352 nm). Ontario's hourly positions (Jacobson database, `ONTARIO.PDF` on tighar.org) show her
    holding station within 5 nm of 2 59 S 165 22 E from 0100 to 1515 GMT, then leaving ESE.

13. **The Sydney telegram, and a track bent toward Nauru** (`telegram.py`). A State Department
    telegram from Sydney of 3 July 1937 (Jacobson database, `RADIOMES/MSG8.PDF`, records 2358
    and 689) relays Nauru: the message "A SHIP IN SIGHT AHEAD" was received at 8.30 pm Sydney
    time (1030 GMT) "when at least 60 miles south of Nauru", the ship "since identified as
    steamer Myrtlebank which arrived Nauru daybreak today". The logbook ship 379140, run on at
    its logged 10.45 kt, is 62 nm south of Nauru at 1030 GMT (65 nm away, bearing 162) and
    reaches the island at 1641 GMT, two hours before sunrise there (1853 GMT). Both facts fit:
    379140 is the Myrtlebank, and this is the first place the name is tied to a primary source
    in this repository. On 30 June Nauru had sent Earhart, through Rabaul and Lae
    (`MSG7.PDF`, record 2138), the position of its new 5,000 candlepower light and a promise of
    "bright lighting all night on island from phosphate field workings". If she steered from
    the Nukumanu position for a point south of Nauru and then for Howland (380,000 draws each):

    | aim point | extra distance | passes Ontario within 12 nm, 1015-1115 | passes steamer | steamer draws on the line by 1918 |
    |---|---|---|---|---|
    | direct to Howland | 0 | 11.6 % | 0.5 % | 39 % |
    | 120 nm south of Nauru | 0.6 nm | 16.2 % | 4.0 % | 48 % |
    | 90 nm south of Nauru | 3.7 nm | 3.5 % | 20.6 % | 54 % |
    | 60 nm south of Nauru | 9.2 nm | 0.1 % | 15.3 % | 50 % |
    | 30 nm south of Nauru | 17.1 nm | 0 | 1.6 % | 36 % |

    A bend of 4-9 nm toward the lights she had been told about removes the conflict in items
    9-11: the steamer is then ahead at 1030, and those flights meet the 157/337 line at a median
    1918 GMT (5-95 %: 1818-2024), six minutes after "we must be on you". They need a steady
    134 kt and the Nukumanu position to be about an hour old when it was radioed at 0718.
    Stress tests (`telegram_sens.py`, aim 90 nm south of Nauru; share passing Ontario / steamer):
    base 3.5 % / 20.7 %; wind 3 kt less northward 9.1 % / 11.5 %; 0718 position read as decimal
    degrees 1.1 % / 22.9 %; window 12 minutes earlier 4.7 % / 19.2 %; 6 nm light range
    1.3 % / 9.1 %; but with the take-off forecast (second leg E by N) 16.3 % / 2.8 %, because the
    aircraft then drifts less far north. What the sighting needs is a true track 60-70 nm north
    of the direct line near 167 E, however it came about. Steamer draws meet the line a median
    62 nm NNW of Howland (35-93) in the base case.

14. **Best-evidence case** (`best_evidence.py`). True wind: the reanalysis less 3.3 kt of northward
    component (item 10). Believed wind: ESE at the 23 kt Earhart reported at 0718, then the
    forecast second leg. The forecast radioed after take-off (Jacobson `MSG8.PDF`, record 3006:
    "winds east south east about twenty five knots to Ontario then east to east north east about
    20 knot to Howland") was sent to the aircraft three times and Lae had "reason believe Earhart
    received these" (`MSG11.PDF`). Then the aircraft meets the 157/337 line a median **30 nm NNW**
    of Howland (5-95 %: 18 SSE to 85 NNW; 32 % within 20 nm) if the second leg was believed ENE,
    and **5 nm NNW** (46 SSE to 57 NNW; 48 % within 20 nm) if E by N. On a direct track it passes
    within 12 nm of Ontario at 1015-1115 GMT in only 0.2 % of draws and of the steamer in none:
    the believed stronger ESE wind holds it south of Ontario. Aimed 90 nm south of Nauru:
    Ontario 15 %, steamer 1 %; aimed 60 nm south: Ontario 12 %, steamer 12-15 %. So under the
    best-supported winds any sighting of a ship means the track ran north of the direct line,
    by some 15-25 nm for Ontario and about 70 nm for the Myrtlebank. Other agents' R49 and R50
    show the limits: the 23 kt report has no direction, and Itasca's log has the wind due east
    in the last hours, so the 3.3 kt correction may not hold on the approach.

15. **Without steady airspeed** (`speedup.py`, `speedup_fuel.py`). Same winds as item 14, but the
    airspeed changes after 1030 GMT by a per-flight amount drawn from N(+5, 10) kt. Flights that
    pass a ship within 12 nm at 1015-1115 GMT and also meet the line between 1842 and 1918 GMT
    (a sun line by about 1907, "we must be on you" at 1912), out of 380,000:
    aim 90 nm south of Nauru: Ontario 8,351, steamer 1,596; aim 60 nm south: Ontario 5,519,
    steamer 17,174; direct track: Ontario 109, steamer 1. The Ontario flights sped up by a
    median 14-15 kt (5-95 %: 3 to 26) from a position taken about 0706 GMT; the steamer flights
    by 5 kt (-6 to +17) from a position about an hour old. Fuel (Johnson schedule scaled by a
    power law, as in `flight.py`): Ontario flights have a median 75 gal left at 1912 GMT and
    run dry at a median 2047 GMT; 63 % are still flying at 2013, and 11-15 % could reach
    Gardner. Steamer flights have 127 gal at 1912, run dry at a median 2213, 84 % still
    flying at 2013, 32 % could reach Gardner. The Ontario reading is therefore possible, but
    it is the reading in which the fuel ends near Howland soon after the last message.
    `check_r46.py` re-runs R46: which ship the Nauru track favours flips with the believed
    first-leg wind alone (13.5 kt favours the steamer, 25 kt favours Ontario).

16. **The logbook ship is very probably the Myrtlebank** (`myrtlebank.py`). The unnamed ICOADS
    logbook (ID 379140) implies the ship left Auckland about 0636 GMT 24 June, reached Nauru
    about 1700 GMT 2 July, left Nauru about 0700 GMT 3 July and was entering Cook Strait, 202 nm
    from Lyttelton, at 0000 GMT 14 July. New Zealand newspapers of 1937 (Papers Past) report
    that the Myrtlebank left Auckland for Nauru on 24 June and left Nauru on 3 July for
    Lyttelton. Both dates and the destination agree. The newspaper facts come from
    search-engine summaries; the archive refuses scripted reading and the pages have not been
    read at first hand here.

17. **The steamer's own course and speed** (`check_r54.py`, `steamer_pos.py`). Another agent (R54)
    read the ship's logged course 340 and speed 11 kt off the card image in the raw ICOADS
    record; re-read here. That puts the ship at 1.5154 S 167.1427 E at 1030 GMT, 60 nm from
    Nauru (the telegram says "at least 60 miles south of Nauru"), not the 1.67 S 167.28 E used
    in items 11-15. With the new position the share of flights passing the steamer within 12 nm
    at 1015-1115 GMT becomes: forecast belief of item 10, aim 90 nm south of Nauru 13.4 % (was
    20.6 %), aim 60 nm 22.2 % (was 15.3 %); best-evidence case of item 14, aim 90 nm 0.3 % (was
    1.3 %), aim 60 nm 7.4 % (was 14.5 %). Ontario shares are unchanged. Item 15 re-run with the
    new position (`STEAMER_POS=r54 python speedup.py`, outputs `out/speedup_r54.json` and
    `out/speedup_fuel_r54.json`): steamer flights that also meet the line 1842-1918 GMT fall
    to 325 (aim 90 nm, was 1,596) and 8,812 (aim 60 nm, was 17,174); they have 125 gal at 1912
    and run dry at a median 2208. Item 11 re-run (`out/sighting2d_r54.json`): on a direct track the
    steamer is passed within 12 nm at 1015-1115 GMT in 0.08 % of draws (was 0.47 %), so Ontario
    is 139 times the likelier sighting (was 25). Item 13's table re-run (`steamer_aims.py`,
    forecast belief of item 10): steamer share 13.4 % aimed 90 nm south of Nauru, 22.3 % at 75,
    22.2 % at 60, 13.2 % at 45, 4.7 % at 30. The best fit is now a track 60-75 nm south of
    Nauru, which is where the telegram puts the aircraft; those flights meet the line at a
    median 1924 GMT, about 60 nm NNW of Howland. On that 60 nm track (`flip60.py`, state at
    1030 GMT exactly, within 12 nm and 45 deg of the heading, Ontario / steamer counts): believed
    first leg 13.5 kt 20 / 3,973; believed 25 kt 1,883 / 2,339; with the true wind 3.3 kt less
    northward 154 / 3,524 and 3,930 / 707. The steamer leads in three of the four cases, Ontario
    in the one with both the stronger believed wind and the corrected wind. Item 12 re-run:
    `out/endgame_r54.json`.

## Limits

* 20CRv3 assimilates only surface pressure, and there were few barometers in the equatorial
  Pacific in 1937; upper winds there are a model climate nudged by sparse data. The ensemble spread
  (5-6 kt) is the honest error bar and may itself be too small. The one strong-wind ship report
  shows the mean field can be wrong by a factor of two locally.
* The fuel model is a simple power law around Kelly Johnson's schedule; priors are listed in
  `flight.py` and `out/flight_summary.json`. It restricts, it does not decide.
* USS Ontario's positions and weather, and Itasca's, come from the Jacobson database's transcription
  of the bridge logs on tighar.org, not from the logs themselves.
* That ICOADS ship 379140 is the Myrtlebank is an inference from matching place, date and arrival
  time; neither source names the other.
* All 2-D results assume a steady airspeed and a simple steering rule; other agents showed they are
  sensitive to the wind forecast assumed (their R30, R41, R46).
* Ship positions in the Dutch deck are 1-degree squares; the British deck gives arc-minutes.
* Nothing here locates the aircraft.

## Files

`common.py` geometry and places - `fetch_20cr.py`, `fetch_icoads.py` downloads - `winds.py`,
`ships.py`, `celestial.py`, `flight.py` analyses - `out/` results as run on 13 Dec 2026 (UTC).

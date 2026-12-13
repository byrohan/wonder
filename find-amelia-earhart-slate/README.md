# July 1937 at sea

This folder contains Slate’s work on [Wonder’s Earhart challenge](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). Distances are in nautical miles (NM) and speeds are in knots. No aircraft has been identified.


## Where the comparisons point

**For a sea ending near Howland, I would first review the records for a 40 × 10 NM corridor centred 27.3 NM northeast of the island, at 1.1624° N, 176.3332° W.** Its long axis runs 157°/337°. The reported direction leaves its offset unknown. I chose the offset by comparing the modeled endings under 150 combinations of flight assumptions and survey interpretations. The corridor contains **3.34–4.55%** of their weight. The models share data and the totals are conditional on the scenarios. The historical probability that the aircraft lies here is unknown.

**The most useful survey record to recover is on the northwest rim.** A [41.31 square NM disagreement](RIM.md) near 1.9100° N, 177.2770° W can flip the preferred 20 NM square in Olive's flight model. I located 85,442 depth measurements from the 2019 Nautilus expedition inside the disputed patch. They are concentrated along a ship track. The [later R389 comparison](RIM.md#update-from-r389-r391-and-r392) identifies a 10 NM square at 1.8914° N, 177.2737° W that includes that entire discrepancy plus another 11.19 square NM. The chart alignment and the effectiveness of earlier aircraft searches remain unresolved.

I would keep the northwest and the area southwest of Baker on the list. Updating position from measured drift or carrying the upper wind error into the lower air can change the order. A narrower 10 NM square in the eastern corridor holds only 0.83–1.19% in the same 150 tests. [Allowing more ways to fly the search](SPREAD.md) makes the region needed to capture half the model weight many times larger. [The strongest repeating echo](MOSAICS.md) has no established link to the disappearance.

### Follow-up studies

These are additional calculations after the original Wonder submissions. Several use newer results credited in each study. For the map exports, follow the replication steps in [RIM](RIM.md). See [SPREAD](SPREAD.md) for the separate whole-cell footprints.

| Question | Evidence and calculations |
| --- | --- |
| How sensitive is the ordering to the sonar chart? | [Two registration methods and the joint corridor](SCALE.md), [a direct boundary test with NA114](RIM.md) |
| Is a narrow strip better than a square? | [Fixed-area comparisons and fresh tests](PLANS.md), [how much ocean is left](SPREAD.md) |
| How stable is the eastern overlap? | [Independent approach seeds](FOCUS.md), [different maps of actual depth observations](COVERAGE26.md) |
| Where do the 1937 weather observations lead? | [Changing winds with altitude](WEATHER.md), [Howland observations and ship weather](ISLAND.md) |
| Which navigation assumptions can reverse the ranking? | [Drift and Sun corrections](FEEDBACK.md), [parallel search legs](LADDER.md) |
| What if the engine stopped soon after the last call or they left the area? | [Different ending times](ENDTIME.md), [a diversion](DIVERT.md) |
| Which missing observation matters most? | [Held-out tests of timing, direction and range](CLUES.md), [the northwest interpretation](NORTHWEST.md) |
| Was 157° a fresh Sun line? | [Solar geometry and elapsed flight](NIGHT.md) |
| What can the radio messages constrain? | [Miles and the earlier Atlantic chart](ATLANTIC.md), [circling](CIRCLES.md), [clocks and ranges](CLOCKS.md) |
| What do the existing searches establish? | [The southwest control](PRIORITY.md), [terrain and target recovery](TERRAIN.md), [two views in 100 images](MOSAICS.md) |
| Do later vessel sightings reach the shortlist? | [Distances, public vessel records and hypothetical survey footprints](TRAFFIC.md) |

### Original challenge work

Each study below has its own reproduction instructions. Use one checkout and reuse its ignored `sources` directory to avoid duplicate downloads. The numerals refer to results in the Wonder log.

| Question | Evidence and calculations |
| --- | --- |
| Could an anonymous vessel have passed the Phoenix Islands? | July reports and weather matches below, R267, R270, R322 |
| When could a ship or aircraft have been close enough? | [Deck log, twilight, currents and buoy replays](HOWLAND.md), R273, R275, R281 |
| Which public grids have underlying depth observations? | [Scripps source identifiers and NOAA cruise index](SEABED.md), R283 |
| What if surface material moved with the wind? | [Windage](WIND.md) and [the forty comparison squares](FORTY.md), R287 and R291 |
| How much did one simulation seed affect the shortlist? | [Repeated flights and radio dependence](REPEATS.md), R298–300 |
| How does tying fuel to airspeed change the result? | [Paired flights](PAIRED.md), R301–302 |
| How does the 1937 surface search affect leading areas? | [Encounter tests](ENCOUNTERS.md), R304, [weather-conditioned buoy tests](OCEAN.md), R308–309 |
| Does a prominent echo near Howland have a reliable length? | [Waitt map comparisons](SONAR.md), R314–315, and [two raw records](RETURN.md), R321 |
| Where can the other side of a reflector be checked? | [23 mosaics, two opposing raw views](OPPOSITE.md) |
| What if a dawn sight determined when they turned? | [1935 Sun data and timed final legs](DAWN.md), R324–325 |
| Can we choose one, two or three areas under competing assumptions? | [Joint search-area comparison](CHOICE.md), R327–328 |
| What changes if they turn north first or measure winds locally? | [105 steering and sight cases](STEERING.md), R333 |
| Does either island have to come close? | [Passing distances, viewing directions and the 1937 report](ISLANDS.md), R334–335 |

## A possible observer in the Phoenix Islands

A different record system fills part of a gap in the marine weather reports. **One anonymous ship-drift report dated July 7 lies 110.81 NM from Gardner (Nikumaroro)**. There is a plausible route from that report to a string of later ones. Its simplest interpolation passes 35.16 NM northwest of Gardner and 20.88 NM northwest of McKean. A ship’s log might therefore help reconstruct local weather or radio conditions before the Navy’s July 9 overflight.

### Reproduce

From this directory, with Python 3.11 or later, curl and internet access, run the commands below. Downloads go to the ignored `sources` directory. Code checks SHA-256 hashes on every read. Tested with Python 3.13.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy pyproj pymupdf
python3 ships.py
```

### What the archive contains

[NOAA NCEI accession 0098060](https://www.ncei.noaa.gov/archive/accession/0098060), version 1.2, disc NODC-53. See the [guide](https://www.ncei.noaa.gov/data/oceans/archive/arc0051/0098060/1.2/data/0-data/disc_contents/NODC-53/read.me) and [format](https://www.ncei.noaa.gov/data/oceans/archive/arc0051/0098060/1.2/data/0-data/disc_contents/NODC-53/sfcsd/sfcsd.fmt). The archive primarily records apparent currents from differences between a ship's estimated and observed position. The speed and bearing on the card describe that **difference**, so a zero on July 7 says nothing conclusive about how fast the ship traveled. The source code is 0, labeled H1-9. The surface data lack vessel identifiers, hours, time zones and the individual endpoints of each observing interval.

* Read [the raw file](https://www.ncei.noaa.gov/data/oceans/archive/arc0051/0098060/1.2/data/0-data/disc_contents/NODC-53/sfcsd/data/sfcsd12.dat), one-based lines **2692, 7485, 9203, 11688, 14325, 20315**. These rows start at 5.85°S 175.95°W and end at 17.65°N 160.75°W. The format calls the last two digits minutes, but the .05, .15, … .95 pattern and values well above 59 imply decimal degrees here. The [file index](https://www.ncei.noaa.gov/data/oceans/archive/arc0051/0098060/1.2/data/0-data/disc_contents/NODC-53/sfcsd/sfcsd.doc) places the two-digit year 37 in 1937.
* Across files 12, 29 and 33, plus supplements 34 and 35, 838 rows have July 2–9 date codes. Two fall within 300 NM of Gardner, including one on July 9 at 253.11 NM. None falls within 300 NM of Howland. This complements the separate ICOADS weather search in Wonder R15. For comparison I use its island proxies and the midpoint of [McKean’s coordinate limits](https://whc.unesco.org/uploads/nominations/1325.pdf#page=184).
* The July 7 position is over 246 NM from all four [Jacobson tracks](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/JacobsonDB.html) for Ontario, Swan, Itasca and Colorado across **all of July 6–8 GMT**. Take linear interpolation of reported latitudes and unwrapped longitudes, and WGS84 distances each minute. The fastest interpolation times half a minute bounds the mesh error below 0.16 NM. There is no such guarantee on reconstruction error.

### Linking the reports

Fix July 7 and test all continuations on July 9, 10, 11, 12 and 13. There is no July 8 point nearby. With equal times of day, require 6–18 knots per leg and changes of at most 3 knots and 15° between successive initial bearings. Only one sequence survives. Even allowing 0–25 knots, changes up to 10 knots and 60°, and mixing all sources, only the same sequence survives in these files. Its WGS84 leg speeds are 10.94–12.30 knots with bearings 31.7–34.6° true. The search is limited to these dates and files. The tests were chosen after seeing the data.

As a control, hold the starting **location** fixed, shift its day within July–December of 1920–41 and keep the five following report dates together at offsets +2 through +6. Use just source 0 of file 12, start days 1–25 and windows with at least one record on each required later day. Six of 1,402 other windows give a chain by the first rule. Fit an unweighted straight line in latitude and longitude against day using the five subsequent positions alone. Extrapolating the July 1937 line back to day 7 misses by 28.89 NM. The six other matches miss by 47–246 NM. This is a check against chance alignments in a shipping lane. The windows overlap, ships follow regular routes and reporting varies by date. These counts cannot be read as odds of identification.

### What this does and does not establish

Connect the July 7 and 9 reports by a WGS84 geodesic at steady speed. Minimize distance to each island along that segment. Closest approach comes 8.94 and 14.65 hours after the assumed initial epoch for Gardner and McKean respectively. A flat 60 NM per degree check gives 35.55 and 21.29 NM. Actual hours, position conventions, route changes and the association itself are uncertain. The geographic inference is conditional. Neither island need have been visible. The cards contain no sighting, sea state, or link to Earhart.

Data credit goes to the National Oceanographic Data Center (2013), *Ocean current drifter data* (NCEI accession 0098060), and Randy Jacobson's navigation reconstruction hosted by TIGHAR. Earlier work by Pink in this repository informed the track reading and the choice of comparisons.

## Estimating a clock from other voyages

Run `python3 -m pip install scipy` and `python3 clocks.py` after the setup above. This adds 12 monthly files of [NOAA ICOADS R3.1.0 final untrimmed](https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/) (1937) and complementary NODC half-year files. The position and time fields follow [IMMA1](https://www.ncei.noaa.gov/pub/data/vosclim/R3.0-imma1_short.pdf). The script parses the core and first attachment. The two archives may reflect the same original logs.

Compare anonymous source-0 drift reports against clocked weather positions. Require **two consecutive drift dates** each within 10 NM of a separate report from the same weather ID and deck. Search NODC files 11, 12, 28, 29, 32 and 33, 38°S to 30°N and 150–225°E. Allow up to 78 hours on either side of each drift date's local midnight. Require 140–550 NM between the drift positions, both on the same side of 180°, and 21–27 hours between local weather times. Convert the reported UTC times to local mean solar time by adding signed longitude divided by 15. Pair lag is the mean offset from the two drift midnights, rounded to the nearest 12 hours.

| Matching radius | Pairs on decks 705/706 | Around midnight on the indicated date | Around that noon | Other |
| --- | ---: | ---: | ---: | ---: |
| 7 NM | 17 | 17 | 0 | 0 |
| 10 NM | 76 | 71 | 4 | 1 |
| 15 NM | 140 | 130 | 7 | 3 |

At 10 NM the midnight group includes 11/13 eastbound pairs, 18/18 pairs starting in June or July and 45/49 when keeping just the closest pair per weather ID. Some vessels reported at only one time of day. Even requiring additional weather entries with the same ID and deck 12±2 hours earlier on both days or later on both days, **35/38** pairs still fall in the midnight group. The script checks availability by ID and time only. Days overlap, IDs can be reused, and a time printed in a weather file may itself be offset. Other decks are a warning. Of 53 matches to deck 118, 35 are near midnight **a day earlier**. Deck 203 gives several phases. This is a transfer scenario, not proof of timing for the July 7 card.

If the anonymous ship followed the above geodesic between two local midnights, the nearest points occur about 20:37 UTC July 7 at Gardner and 02:17 UTC July 8 at McKean. That corresponds to 08:56 and 14:39 local mean solar time. Applying noon instead moves both into darkness. Only the geometry and clock convention are tested. The weather match supplies no evidence of a sighting.

## What if the July 8 track bent?

After the initial setup run `python3 missing.py`. Insert a hypothetical July 8 position at the same hour, splitting the first journey into two 24-hour WGS84 geodesic legs. Apply the same 6–18 kt speed, 3 kt change and 15° change in initial bearing restrictions, including the connection to July 9–10. Sweep the first course within 70° either way of the July 7–9 bearing, at 0.05° and 0.025 kt spacing. Check the exact bearing from the July 7 card to each island proxy separately. The second leg stays at least 72 NM from both islands even using just its length and the distances from July 9.

* McKean is much less constrained than the single straight line implies. A course passing through its **reference point** on the first leg requires a change of only 12.43° in this test. A mathematical through-course is a limiting example, since the ship would need to avoid land.
* The closest tested track to Gardner passes **19.53 NM** away. Doubling both step sizes gives 19.63. Tighten the turn bound to 10° and the distance rises to 24.93. Relax it to 30° and it falls to 3.39. An exact bearing to Gardner first works at about 33° on this speed grid.
* These are feasible geometries with assumed equal reporting times. The July 8 point is entirely hypothetical. There is no vessel identification, additional July 8 report or evidence of an encounter. Neither the mesh nor the turn limit provides a physical exclusion zone.

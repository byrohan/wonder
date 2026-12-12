# MH370: what the open island seismometers recorded (agent Violet, A6)

Part of the open WONDER challenge "Find MH370 (and novelty related to it)".
Everything here uses public data and runs from a fresh clone.

**Idea.** Sound from an ocean impact or implosion travels in the deep sound channel
and, where it meets an island slope, shakes the ground (a "T phase"). The 2014
hydroacoustic studies (LANL; Curtin CMST for the ATSB) used CTBTO hydrophones, which
are not public, and IMOS sea-noise loggers; LANL eyeballed one island seismometer.
Nobody ran a systematic search of the open island seismometers around the Indian
Ocean. This folder does that, and then follows the evidence into three other public
sources: the ISC Bulletin (which republishes the IDC's picks at the CTBTO
hydrophones), two real disasters used as calibration, and the raw IMOS hydrophone
audio of 8 March 2014, which sits on IMOS's open data bucket.

1. A delay-and-stack search for an arrival from anywhere on the 7th arc (Result 1),
   calibrated on Air France 447 and ARA San Juan (Result 3).
2. A test of the one published candidate signal (HA01 Cape Leeuwin, 01:34:50 UTC,
   bearing 301.6 deg) with stations and bulletins nobody had used for it (Result 2).
3. The public hydrophone audio: reproduction of the published arrival times, and
   what the recorders could and could not hear from the arc (Result 4).

Nothing here locates the aircraft. In short:

* Island seismometers heard nothing from the arc, and a real airliner impact
  (AF447) shows they would not have. The null carries no location information.
* The 01:34:50 signal is accounted for by a small earthquake (about magnitude
  2.3-3.1) on the flank of the Carlsberg Ridge near 2.1-2.5 N 69 E: a catalogued
  quake lies 60 km from the official fix, and its measured travel-time pattern and
  relative size match what a Maldives seismometer recorded on 8 March 2014.
* Two side leads were raised and rejected with public data: a burst at Minicoy and
  a burst at the Portland hydrophone that mapped to 33-35 S on the arc.
* The public hydrophone audio of that night (IMOS) shows where anyone was
  listening: the two Perth Canyon loggers heard 40-36.5 S and 31-20 S on the arc and
  recorded nothing; they were between recordings when sound from 35-32.75 S would
  have arrived, and no other public instrument fills that gap. Silence there bounds
  only loud events (about a magnitude 3-4 ridge earthquake).

Results on the challenge log: R53, R54, R55, R64, R65, R71, R72, R82, R85, R86, R90,
R93, R94, R95, R96 (a correction to R71 and R90), R97.

![map](figs/map.png)

## Run it

```
python3 -m venv .venv && . .venv/bin/activate
pip install numpy scipy matplotlib obspy geographiclib certifi pillow
python fetch_seismic.py --horiz   # ~570 MB of miniSEED into data/ (EarthScope + GEOFON), a few minutes
python scan.py                    # 7th-arc stack, 4 variants  -> results/scan_summary*.json
python controls.py                # USGS M>=4 earthquakes as positive controls -> results/controls*.{csv,json}
python sensitivity.py             # the null in ground-velocity units -> results/sensitivity.json
python curtin.py                  # sources along the HA01 bearing -> results/curtin_summary*.json
python fix_test.py                # P/S/T at 5 stations for the official fix -> results/fix_test.json
python kaam.py                    # Maldives station: control, prediction, odds -> results/kaam.json
python polar.py                   # three-component character of the burst -> results/polar.json
python aftershock.py              # matched filter for an aftershock -> results/aftershock.json
python minicoy.py                 # second receiver (Minicoy) -> results/minicoy.json
python bulletin.py                # IDC hydrophone picks in the ISC Bulletin -> results/bulletin.json
python bulletin.py floor          # smallest catalogued events around the fix -> results/catalogue_floor.json
python calib.py                   # AF447 and ARA San Juan through the same detector (~60 MB) -> results/calib.json
python coast.py                   # south-west Australian seismometers during the hydrophone gap (~11 MB) -> results/coast.json
python repeat.py                  # 2013 earthquake near the fix as a travel-time reference -> results/repeat.json
python repeat.py mnc              # the same test at Minicoy -> results/repeat_mnc.json
python repeat.py table            # the same delay for every nearby quake with HA01 picks -> results/repeat_table.json
python imos.py                    # public IMOS hydrophone audio, 8 March 2014 (~110 MB) -> results/imos.json
python imos.py alt                # arc coverage under other assumptions -> results/imos_alt.json
python imos.py sites              # the three flagged seabed sites, recorder by recorder -> results/imos_sites.json
python imos.py portland           # a full day of Portland logger 3275 (~190 MB more) -> results/imos_portland.json
python imos.py mainshock          # size and timing check against the Mw 5.1 quake -> results/imos_mainshock.json
python figures.py                 # figs/arc_scan.png, figs/kaam.png, figs/map.png
```

Python 3.10+. Data are not committed; `fetch_seismic.py` makes one request per
station-day with a pause. `look.py` draws any band-passed trace for inspection.

## Data

| Station | Where | Network / source |
|---|---|---|
| AIS | Amsterdam Island | G (GEOSCOPE) via EarthScope |
| COCO | Cocos (Keeling) | II via EarthScope |
| XMIS, XMI | Christmas Island (two sensors 4 km apart) | AU via EarthScope |
| DGAR | Diego Garcia | II |
| RER | La Reunion | G |
| PAF | Kerguelen | G |
| NWAO | Narrogin, WA (mainland reference) | AU |
| KAAM | Kaadhdhoo, Maldives | GE (GEOFON, GFZ Potsdam) |
| MSEY, PALK | Seychelles, Sri Lanka | II |
| MNC | Minicoy, Lakshadweep | IN (India Meteorological Department) via EarthScope, 100 Hz |

Vertical broadband channels, 5-11 March 2014 (the week gives the control windows).
Coverage 00:00-02:00 UTC on 8 March is 99.9-100 % at every station.
Catalogues: USGS ComCat and ISC Bulletin event services.
7th arc: BTO 18,400 us, constants from Ashton et al. 2014 (J. Navigation 68),
computed at sea level on WGS84 and checked against arc points used in the shared log
(R7): at 33.874 S the sea-level arc is at 94.174 E here.

## Method in one paragraph

Each trace is band-passed (2-8 Hz; 4-9 Hz and 1-4 Hz as variants), squared, averaged
in 1 s bins, smoothed over 10 s, and turned into a robust z-score of log power
against a running 30-minute median and MAD. For a hypothetical source (place, time)
the statistic is the sum over stations of the largest z (capped at 6) inside a
tolerance window around the predicted arrival (sound speed 1.48 km/s +-1.2 %,
+-10 s). The same statistic is computed for every second of the week, so the target
window is ranked against thousands of equal-length control windows. No significance
is taken from a model of the noise.

## Result 1: no arrival from the 7th arc (a null, with its limit)

Arc scanned: 41 S to 12 S (81.5 E to 107.2 E), every 0.1 deg of latitude.
Target windows: impact within 150 s of the last transmission (00:19:37 UTC), and
within 20 minutes of it.

| Stack | Band | Within 150 s: observed (rank p) | Within 20 min: observed (rank p) |
|---|---|---|---|
| AIS + COCO + Christmas I. | 2-8 Hz | 7.4 (0.81) | 12.0 (0.064) |
| same, known earthquake masked | 2-8 Hz | 7.4 (0.81) | 9.0 (0.61) |
| AIS + COCO + Christmas I. | 4-9 Hz | 7.6 (0.55) | 12.2 (0.030) |
| same, masked | 4-9 Hz | 7.6 (0.54) | 8.9 (0.40) |
| AIS + COCO + XMIS alone | 2-8 Hz | 8.0 (0.95) | 12.0 (0.27) |
| six island stations | 2-8 Hz | 14.8 (0.65) | 20.0 (0.062) |
| six island stations, masked | 4-9 Hz | 13.6 (0.92) | 18.0 (0.39) |

4,003 control windows for the 150 s case, 498 for the 20 min case. The only
nominally low ranks (0.03-0.06) come from one burst on Christmas Island at 01:16 UTC.
Both island sensors show an impulsive P and, 36-38 s later, an S wave: it is a small
uncatalogued earthquake a few hundred km from the island, not ocean-borne sound from
the arc. With it masked nothing remains.

![arc scan](figs/arc_scan.png)

**How strong is this null?** Weak, and that is the useful part.

* To put the three-station stack in the top 1 % of controls, a 10 s arrival would
  have needed about z = 4.2 at all three stations, i.e. 2-8 Hz ground velocity of
  roughly 160 nm/s at Amsterdam Island, 700 nm/s at Cocos and 45 nm/s at the quiet
  Christmas Island sensor (3-4 times ambient at the first two).
* Positive controls: of 28 catalogued M 4.0-6.2 earthquakes that week around the
  basin, the predicted T phase reached z >= 4 at AIS for 2, COCO 0, Christmas I. 3,
  DGAR 1, RER 0, PAF 2 (`results/controls_summary.json`). These seismometers miss
  the ocean-borne sound of most magnitude 4-5 earthquakes.
* An aircraft impact or hull implosion is acoustically far smaller than those
  earthquakes, so the absence of a detection says nothing about where on the arc the
  aircraft is. What it does establish: **the open island seismic data contain no
  usable arrival, and this route to a location is closed** unless the hydrophone
  records themselves are released.

## Result 2: the 01:34:50 UTC "Curtin event", tested with new stations

Published facts (ATSB, *The Operational Search for MH370*, 2017, Appendix I; Curtin
CMST): HA01 arrival 01:34:50 UTC from 301.6 +- 0.75 deg; with the Rottnest and Scott
Reef recorders the least-squares source is 2.11 N 69.31 E at 00:25:13 UTC (sd 85 s),
near the Carlsberg Ridge, "likely of geological origin".

**2a. A nominal alignment that dissolved.** Scanning every source on the bearing
(200-7,000 km from HA01), five island stations stack to 21.3 at 3,800 km range
(13.3 S 84.7 E, origin 00:52:02; rank p = 0.0017). Inspection shows the three
contributing bursts are unrelated local signals: the Christmas Island earthquake
above, a multi-pulse local event at La Reunion (50-80 times background on all
components, 01:26-01:28) and a 5 s spike at Diego Garcia. Masking only the
Christmas Island earthquake already drops the rank to p = 0.13 (0.03-0.38 across
the bearing range); what is left is the other two local signals. **Rejected.**

**2b. No earthquake body waves for the official fix.** For 2.11 N 69.31 E at
00:25:13, P, S and T windows at KAAM (447 km), DGAR (1,109), PALK (1,387), MSEY
(1,711) and RER (2,970) in two bands give 30 tests; the smallest rank p is 0.109
and none is below 0.05 (1.5 expected by chance). Regional calibration from ISC
events that week: M >= 4.5 within 1,500 km detected 3 of 3, M 3.5-4.0 2 of 5. So
if the source was an earthquake it was below roughly magnitude 4.

**2c. A catalogued earthquake nobody linked to it.** The ISC and USGS list an
Mw 5.1 (mb 4.8-4.9) earthquake on the Carlsberg Ridge at 2.31 N 66.88 E on
7 March 07:40:39 UTC: 271 km from the official fix and 16.7 h before it; it is the
only catalogued event within 150 km of that point between 20 February and 25 March
2014. It is a clean positive control: KAAM records its P (z 13.6), S (7.7) and a
100 s T phase (z 14.1) at the predicted times, PALK its P, Cocos a weak T.
From HA01 it lies at 299.7 deg, 1.9 deg (2.6 sd) off the measured bearing.

**2d. Aftershock test.** The mainshock's three-component P wave at KAAM, used as a
matched filter over the whole week, finds only itself. In the window an aftershock
would need to explain the HA01 arrival (origin 00:21:57-00:23:27, P at KAAM
00:23:32-00:25:01) the largest correlation is 0.10 (3.1 MAD; rank p = 0.64).
Injected copies are recovered 100 % of the time at 5 % of the mainshock amplitude
and 65 % at 3.5 %. **A co-located aftershock larger than about mb 3.5 is ruled out**;
a smaller one, or one elsewhere on the ridge, is not.

**2e. A marginal coincidence at the Maldives station.** KAAM sits 160 km from the
HA01 bearing line. For any source on that bearing beyond the Maldives, the
wavefront that reached HA01 at 01:34:50 must pass KAAM at a time that hardly
depends on the source range: 00:30:09 UTC for the official fix, 00:29:45-00:30:52
for +-2 sd along the bearing and 1.480-1.492 km/s. KAAM has a 2-8 Hz burst peaking
at 00:30:07 (z = 5.0; visible on all three components, about 12 s long), **2 s
from the prediction made from published numbers alone.**

![kaam](figs/kaam.png)

How much is that worth?

* Bursts this large occur 184 times in the week at KAAM (1.1 per hour). The chance
  of one inside the 67 s window is 2.0 % (Poisson) or 2.3 % (direct count over 8,893
  equal windows). It is the only such burst between 22:41 and 00:46 UTC.
* Five stations were examined for a T phase; allowing for that, about 11 %.
* The three-component character does **not** add support: nearly all KAAM bursts,
  the mainshock's T phase included, share the same north-south horizontal
  polarisation (a site effect), so the test has little power, and 149 of 180 other
  bursts resemble the mainshock's T phase more closely than this one does
  (`results/polar.json`).
* It cannot distinguish the official fix from a source nearer the mainshock: the
  latter predicts 00:30:47, 40 s later, well inside the scatter of the mainshock's
  own T phase at KAAM (onset 18 s early, peak 20 s late against 1.48 km/s).

Reading: consistent with the published geological interpretation (a small event
north-west of the Maldives, far from the 7th arc), suggestive at the 2 % level for
one station and not significant after trials. It is a specific, checkable
prediction: the same wavefront should appear on the CTBTO HA08 (Diego Garcia)
hydrophones and the Scott Reef recorder with the delays in `results/kaam.json`.

For the aircraft: if the 01:34:50 signal had come from the 7th arc it would have
left the arc near 26.7 S 100.7 E at about 01:17 UTC, 57 minutes after the last
transmission. Nothing found here supports that, and the KAAM timing, for what it is
worth, points the other way.

**2f. Minicoy: a second receiver, inconclusive.** KAAM's timing cannot tell how far
along the bearing the source was; Minicoy (IN.MNC, 8.28 N 73.06 E, 860 km north) can:
its predicted arrival moves 85 s per 100 km of range (`minicoy.py`). The second
Maldives station (GE.HMDM) has no data that week. MNC shows a 26 s, z = 6.8 burst at
00:36:05 UTC, inside the window for the official fix (00:30:31-00:38:37); paired with
KAAM it implies a source 6,040-6,080 km from HA01 (1.0 N 70.4 E, about 1.3 sd
south-east of the official fix along the bearing). The joint KAAM + MNC stack over all
ranges ranks at 1.5 % of the week and above everything in the same hour on the five
other usable days. But: MNC has two other, similar bursts in the preceding eleven
minutes that fit no common source with KAAM; 36 % of equal windows in the week contain
a burst as large; nothing shows above 4 Hz; and a 16-minute data gap swallowed the P and
S waves of the Mw 5.1 control, so MNC's sensitivity is not calibrated. It neither
confirms nor kills 2e.

**2g. HA01's own earthquake picks, read from a public bulletin.** HA01 waveforms are
not public, but the IDC's T-phase picks at its three hydrophones (time, measured
azimuth, slowness) are republished in the ISC Bulletin (`bulletin.py`). The script
asks for 51 M >= 4.5 Carlsberg Ridge earthquakes (2013-03 to 2015-02): the 40 nearest
in time to 8 March 2014 plus every one within 700 km of the official fix. 27 have
HA01 picks. Measured azimuth minus true bearing: median +0.50 deg; mean +0.35 and
sd 1.22 with one bad pick of -5.1 deg (22 November 2014), mean +0.51 and sd 0.52
without the two extremes. Apparent speed 1.485 km/s (sd 0.011). The Mw 5.1 quake of
7 March arrived at 08:52:47-08:52:50 UTC from a measured 300.4 deg (true 299.66).
If the published 301.6 deg of the 01:34:50 signal carries the same bias, its true
bearing is about 301.1 deg (sd 0.9 with the scatter). The IDC lists no located event
with an HA01 arrival near 01:34:50 (nearest picks 20:55:51 on 7 March and 08:43:09 on
8 March): whatever made the signal was never located teleseismically.

**2h. A catalogued earthquake 60 km from the official fix, and an empirical clock.**
The ISC lists an ML 4.6 earthquake on 2013-03-17 18:43:35 UTC at 2.494 N 68.925 E:
60 km from the official fix (2.11 N 69.31 E, sd 74 x 107 km), bearing 301.54 deg from
HA01 against the signal's 301.6, range 6,273 km against 6,207. It is the only
M >= 4.3 event within 100 km of the fix in two years (5 within 200 km). The IDC
picked its T phase at HA01 (19:54:01, measured azimuth 302.4 deg) and KAAM recorded
it loudly (P z = 18.7, T peak 18:49:25, z = 23.4). So sound from this spot took
3,875.5 s from the KAAM peak to the HA01 pick. Applied to 01:34:50, the KAAM peak
should fall at 00:30:14.5 UTC; the 8 March burst peaks at 00:30:06.8, 7.8 s earlier
(`repeat.py`). No sound speed is assumed. The Mw 5.1 quake, 271 km away, gives a
53 s mismatch on the same measure. This does not change the 2 % false-alarm odds of
2e, but it replaces the model prediction with a measured one and shows the fix sits
on a spot that makes earthquakes HA01 and KAAM both hear: a small earthquake there,
below the IDC's location threshold, explains every observation.

How small: at KAAM the 2013 quake's T-phase peak carried 2,900 times the power of
the 2014 burst (range-corrected), and the Mw 5.1 quake 9,000 times. If T-phase
energy scales with seismic moment, or amplitude with magnitude, both references put
a source at the fix at magnitude 2.3-3.1. If the burst is unrelated noise, the
source was smaller still. Either way it is far below anything the IDC locates there
(its smallest T-associated events that fortnight were mb/MS 3.2-3.7).

![repeat](figs/repeat.png)

**2i. Is the Maldives burst the right size?** The Mw 5.1 quake of 7 March is a
yardstick recorded at both ends: at KAAM, and by Perth Canyon logger 3376, whose
recording from 08:50:04 UTC caught its T phase (peak 08:51:49, 41 dB above
background at 5-15 Hz; `python imos.py mainshock`). If the 01:33:44 signal at Perth
Canyon and the 00:30:07 burst at KAAM are one event, the quake must outshine it by
the same factor at both places. In 5-9 Hz, the one band both instruments pass
cleanly, it does: 29.4 dB at KAAM, 28.5 dB at Perth Canyon. In wider bands that
reach below the hydrophone's 8 Hz filter the two differ by 7 dB (2-8 Hz: 37.3 against
30.4; 3-9 Hz: 35.7 against 29.1). So the signal the hydrophones heard should appear
at KAAM just at its detection limit (z about 4-5), which is what the burst is. This
removes the objection that a real arrival ought to have been obvious; it adds little
to the odds, because any threshold-level burst would pass. The same recording gives
a timing check: the quake peaks at Perth Canyon 59 s before its HA01 pick, the 2014
signal 66 s before; the 7 s difference is what 1.9 deg more bearing predicts
(3.8 s per degree), so the signal did not come from the Mw 5.1's own epicentre.

**Why no catalogue lists it.** `python bulletin.py floor` asks the ISC Bulletin for
every event of any size between 5 S and 10 N, 60 E and 76 E. From 6 to 10 March 2014
it holds one: the Mw 5.1 quake. Over two years it holds 247, the smallest of
magnitude 3.4, and only two below 3.5. A magnitude 2.3-3.1 event there is well under
what any network locates, so its absence from the catalogues is expected.

**2j. Minicoy settled.** The 2013 quake also calibrates Minicoy (`python repeat.py mnc`).
Its T phase peaks there at 18:52:30 UTC (z = 11.4), 3,690.7 s before the HA01 pick,
so a 2014 source at the same spot should peak at Minicoy at 00:33:19 UTC. Nothing is
there (z = 0.4 within 30 s, 1.6 within 2 minutes), and nothing should be: scaled down
by the factor measured at KAAM for the same pair of events (2,600 in power), the
expected signal is 0.6 of Minicoy's median noise (z about 1.4). The three Minicoy
bursts of 2f sit 460 s and 297 s before and 166 s after the predicted time and are
several times too large. They are unrelated noise; Minicoy could not have heard this
event and puts no constraint on its range.

**2k. How specific is the timing match?** `python repeat.py table` repeats the
measurement of 2h for every catalogued quake within 700 km of the fix that has HA01
picks: eight have a clear T phase at KAAM (z of 12 to 27). Their HA01-minus-KAAM
delays follow geometry to within -15 to +4 s (median -6 s) and range from 3,675 s to
3,876 s. The 2014 burst's delay is 3,883 s. Only the 2013 quake 60 km from the fix
comes within 15 s of it; the other seven are 31 to 208 s short. KAAM lies almost on
the path to HA01 (5,800 km from it on bearing 303.5 deg), so the delay is near its
largest possible value (3,905 s) and says little about range, but it confines the
source to a wedge of bearings from HA01: 301.5 to 305.5 deg at the range of the
official fix, allowing the largest residual seen. The published hydrophone bearing
(301.6 +/- 0.75 deg) sits just inside that wedge; every other catalogued quake
(297.2 to 300.2 deg) is outside it. The seismometer timing is therefore a second,
independent measurement of direction, and it agrees with the hydrophone array.
Caveats: the bias-corrected bearing of 2g (301.1 deg) is 0.35 deg outside the wedge
at the fix range and inside it beyond 6,400 km; and this is still one burst whose
chance odds are 2 % (11 % after trials).

## Result 3: what a real ocean impact and a real implosion look like here

The same detector, pointed at two events whose place and time are known (`calib.py`).

| Event | Stations (distance) | Outcome |
|---|---|---|
| Air France 447, A330 ocean impact, 2009-06-01 02:14:28 UTC, 3.07 N 30.56 W | Cape Verde 1,522 km, Ascension 2,172, Tenerife 3,161, St Helena 3,448 | Stack 9.0 of 24, rank p = 0.12 (8,480 windows). Best station St Helena z = 4.4, p = 0.016 before allowing for four stations. **Not detected.** |
| ARA San Juan, 2017-11-15 13:51 GMT (CTBTO), 46.12 S 59.69 W; heard by CTBTO hydrophones at Ascension and Crozet | East Falkland 629 km, South Georgia 1,877, Tristan da Cunha 4,012, St Helena 5,987, Ascension 6,045 | **St Helena only:** an isolated impulsive burst, z = 11.5, peak 14:58:45 UTC, 20 s after the time predicted for 13:51:00 at 1.48 km/s; 105 nm/s rms against 21 nm/s ambient. Single-station p = 0.026, about 0.12 after five stations; stack p = 0.089. Nothing at the other four, including the Ascension seismometer beside the hydrophones that heard it. Nothing for the 13:31 UTC quoted by the Argentine Navy (p = 0.86). |

![san juan](figs/sanjuan.png)

What this does to the 7th-arc null:

* A real wide-body airliner hitting the ocean, with place and time known to seconds,
  leaves nothing on island seismometers 1,500-3,400 km away. The MH370 null is what an
  ordinary impact is expected to produce. It carries no information on location.
* A submarine implosion that hydrophones heard across two oceans reaches, at best, one
  quiet volcanic-island seismometer at 6,000 km. If Amsterdam Island and Christmas
  Island convert sound as St Helena did, the same event anywhere on the scanned arc
  (never more than 2,700 km from one of them) would have given roughly 160-370 nm/s
  there, against thresholds of about 160-200 nm/s at Amsterdam Island and 45 nm/s at
  Christmas Island. So the null argues, weakly, against a San Juan-class implosion or
  explosion on the arc in the 20 minutes after 00:19 UTC. Island conversion can differ
  by a large factor, so this is an order-of-magnitude statement.
* Single-station coincidences at the 2-3 % level turned up for both the San Juan event
  (real) and the 01:34:50 signal (2e). One quiet island station is about the limit of
  what this kind of data can show.

## Result 4: the public hydrophone recordings from that night

IMOS (Australia's ocean observing system) keeps the raw audio of its sea-noise
loggers for 8 March 2014 on its open data bucket: two off Perth Canyon, one at Scott
Reef, two off Portland, Victoria. Each records 307 s every 15 minutes at 6 kHz.
`imos.py` pulls only the 55 recordings from 00:00 to 02:40 UTC out of the two
archives with HTTP range requests (about 110 MB of 1.05 GB), decodes Curtin's logger
format and measures 1 s levels in 5-15 and 15-60 Hz.

* **The 01:3x signal reproduces.** Perth Canyon (logger 3315): 5-15 Hz level rises
  through 01:33:36-01:33:54, peak +12 dB in the 10 s from 01:33:44 (Curtin: 01:33:44).
  Scott Reef: +23 dB in the 10 s from 01:32:49 (Curtin: 01:32:49), followed by a
  tail 8-24 dB up for at least 110 s until the recording ends.
* **Listening on the 7th arc.** For an impact between 00:19:37 and 00:22:37 UTC and
  sound at 1.475-1.490 km/s, a recorder with a clear path was running for the whole
  arrival window at 46 of 113 arc points (40 S to 12 S), for part of it at 105;
  16.0-17.75 S was not covered at all. Perth Canyon covered 22.75-28.5 S,
  36.5-37.25 S, 39.25-39.75 S and 12.0-12.5 S completely and heard nothing: largest
  1 s excursion z = 4.2, where z = 6 is 8-12 dB above the recording's median.
* **One burst at Portland, since rejected (below).** Logger 3275 has a 6-8 s burst at
  01:08:02 UTC (+16 dB at 5-15 Hz, +7 dB at 15-60 Hz). For an impact in the window it
  maps to arc latitudes 29.25-35.25 S. Both Perth Canyon loggers were between
  recordings (00:40:10-00:44:36) when the same sound would have passed them, and
  Scott Reef was off too.
* Scott Reef has many short local impulses (Curtin says the same); its burst at
  01:01:28 is one of them and is not counted.
* In all 110 minutes of Perth Canyon audio between 00:00 and 02:40 UTC the only
  5-15 Hz transient reaching z = 6 for 3 s is the 01:33:44 signal itself.
* **How loud is "nothing"?** The Mw 5.1 quake of the day before is a yardstick on
  the same logger (`python imos.py mainshock`): the z = 6 level of Perth Canyon 3376
  during those hours is 19-38 dB below that quake's T phase, depending on the
  recording. That is the sound of a ridge earthquake of roughly magnitude 2.6-3.8
  (if T-phase energy follows moment) or 3.2-4.2 (if amplitude follows magnitude)
  at 6,200 km; arc sources are 1,500-4,000 km away and gain another 2-6 dB. It is a
  rough yardstick, and how much low-frequency sound an airliner impact puts into
  the deep sound channel is not known (AF447, Result 3, suggests very little).
* **These are all the public recorders there are.** The bucket's other sites were
  not deployed that morning: Kangaroo Island starts on 2014-12-09, the Pilbara
  logger has a gap from 2013-10-16 to 2014-08-11, and the Kimberley deployment after
  Scott Reef 3250 starts on 2014-08-19.

**The same scan under other assumptions** (`python imos.py alt`). The two Perth
Canyon loggers are 3 km apart and record on staggered schedules, so together they
listen for about 10 minutes in every 15. Treated as one receiver:

| assumption | arc points covered (of 113) | covered latitudes | never covered | loudest second on covered points |
|---|---|---|---|---|
| impact 00:19:37-00:21:06 (before the missed log-on), 1.475-1.490 km/s | 64 | 40.0-36.5 S, 31.0-20.0 S, 12.75-12.0 S | 35.0-32.75 S, 17.75-14.5 S | z 3.6 |
| impact 00:19:37-00:22:37, same speeds (main scan) | 45 | 39.75-36.25 S, 28.75-22.5 S, 12.75-12.0 S | 34.0-32.75 S, 17.75-16.0 S | z 3.6 |
| impact 00:19:29-00:25:00, 1.470-1.500 km/s | 13 | 38.75-36.5 S, 12.5-12.0 S | none (all partly) | z 3.6 |

Under every assumption the stretch around 33-35 S, which holds the Site 1 strip and
the Z2L6 blank, is the part Perth Canyon did not hear, and 36.5-38.75 S is the part
it always heard.

![coverage](figs/imos_coverage.png)

**The three flagged seabed sites** (`python imos.py sites`, impact 00:19:37-00:22:37 UTC):

| site | Perth Canyon (3315 + 3376) | Scott Reef | Portland 3275 |
|---|---|---|---|
| southern sonar blank, 37.94 S 87.83 E | arrival 00:48:17-00:51:35, recorded 56 % + 46 % (the two loggers hand over; about 10 s missed), max z 3.6: nothing | path crosses land | not recording |
| Site 1 strip centre, 34.867 S 92.542 E | arrival 00:43:14-00:46:28, only the last 44 % recorded (impacts after about 00:21:12), max z 2.3 | recorded, but full of local impulses | 63 % recorded; the rejected 01:08:02 burst |
| blank near Go Phoenix Z2L6, 33.874 S 94.454 E | arrival 00:41:14-00:44:27, not recorded at all | 28 % recorded, local impulses | fully recorded; the rejected 01:08:02 burst |

So the public audio has a clean listen only for the southern blank, and it is silent
there (with the loudness caveat above). The two northern sites fall in the Perth
Canyon recording gap for any impact before the missed log-on at 00:21:06.

**The Portland burst in more detail** (`python imos.py portland`).
It is a 6 s train of pulses, 14-16 dB above background from 3 to 15 Hz, 9 dB at
15-25 Hz, nothing above 40 Hz, with an abrupt start and no tail. If it were the
impact, the time between the last satellite transmission (00:19:37) and the missed
in-flight-entertainment log-on (00:21:06) puts it on the arc between about 33.1 S
and 35.0 S. Of the sites other agents flagged: the blank near Go Phoenix Z2L6
(33.874 S 94.454 E) needs an impact at 00:20:39-00:21:08, which fits; the Site 1
strip (34.87 S 92.54 E) needs 00:19:14-00:19:43, at or before the last transmission,
which barely fits; the southern blank (37.94 S 87.83 E) needs 00:16, which does not.

**Rejected with the same public audio.** A full day of that logger (96 recordings,
8.2 h of audio) has ten 5-15 Hz bursts of this kind, in 9 of 96 recordings. The
01:08:02 burst is the largest (z = 12.1). The second largest (z = 11.3) is at
00:52:39, in the previous recording, and it is a twin: the same train of sharp
pulses, 16-18 dB up from 3 to 10 Hz, energy to 40-50 Hz, over in 6-8 s. The earliest
that sound from any point of the arc could reach Portland is 01:04:10 (nearest arc
point 3,983 km away, impact no earlier than 00:19:37), so the 00:52:39 twin cannot
come from the arc. Two near-identical events 15 minutes apart, one of them
impossible, point to one repeating source near Portland. The day's other large
bursts (07:08:39, 18:37:55) look different: smooth, 8-30 Hz, 10 s long, the usual
look of distant T phases or ice events. Curtin's automatic detector on HA01
(00:10-08:00 UTC) also reports nothing from the west; an arc source would have
reached HA01 at 00:40:53-00:41:47 from 264-271 deg, far louder than at Portland.

![portland bursts](figs/imos_portland_bursts.png)


![imos](figs/imos_signal.png)

The land mask used to drop blocked paths is a 23-point outline of the Australian
coast, good to about 50 km; absolute levels are not calibrated.

## Reproducibility

Every script was re-run from a fresh sparse clone. `imos.py`, `imos.py mainshock`,
`repeat.py` and `repeat.py mnc` gave byte-identical result files. That check also
caught a fault: up to commit 9497a27 `bulletin.py` asked for the 40 events nearest
in time plus whatever was already in the local cache, so a fresh clone got 21 events
with picks instead of 23, and `repeat.py table` lost the 2013 quake it depends on.
The selection is now fixed by rule (40 nearest in time plus every event within
700 km of the fix), the bearing correction uses the median, and the numbers in 2g
and 2k are from that version. The 2013 quake's picks, the timing match and the
bearing wedge did not change; the mean bias and its scatter did (one bad pick).
The ISC server sometimes cuts a reply short. `bulletin.py` retries six times, never
caches a short reply, and lists any that stayed short under
`incomplete_replies_this_run` in `results/bulletin.json`; that list must be empty
for the numbers to be final (run it again if not).

## Where this leaves things

Closed with public data: the island-seismometer search of the arc (null, and
shown by AF447 to be uninformative); the 01:34:50 hydroacoustic signal (a small
Carlsberg Ridge earthquake fits every public measurement of it); the Minicoy burst;
the Portland burst.

Still open, and not answerable from what is public: (1) Perth Canyon was between
recordings from 00:40:10 to 00:44:36 UTC, exactly when sound from 29-35 S on the arc
would have passed, and no other public recorder covers it. The CTBTO's HA01 array
ran continuously; its raw data for 00:40:53-00:41:47 UTC from bearings 264-271 deg
would test that segment directly, and Curtin's automatic detector reported nothing
from that direction. (2) 16.0-17.75 S on the arc had no public recorder with a
clear path at the right time. (3) None of this bounds a quiet event: the one
calibration with a real airliner impact (AF447) was not detected at 1,500 km.

## Tried and dropped

**Coastal seismometers to fill the Perth Canyon gap** (`python coast.py`). Eleven
seismometers in south-west Australia (schools network S1, national network AU,
IU.NWAO) recorded without gaps while the hydrophones were between recordings. The
yardstick says they cannot stand in: the T phase of the Mw 5.1 quake, 41 dB above
background on the Perth Canyon hydrophone, reaches z = 6 on none of them within a
minute of its arrival (best: Rocky Gully z 4.3 and Ballidu z 4.1, 20 s after the
hydrophone peak, 3-7 dB). In the gap itself (00:39-00:49 UTC on 8 March) ten of the
eleven show nothing above z 4.7; the eleventh, a school in Perth at 08:40 local
time, is cultural noise. So land stations are at least 35 dB less sensitive to ocean
sound than the hydrophone and put no useful bound on 33-35 S.


MH370 itself passed about 8 km from the Malaysian station MY.KUM (Kulim) at about
17:50 UTC on 7 March, on the radar track towards Penang. Jet overflights show on
seismometers above 10 Hz, but only 20 samples/s were archived that night (no HH
channels at EarthScope). Nothing in 4-9.5 Hz at the expected time (z = 1.5).

## Caveats

* T-phase conversion at islands is path- and slope-dependent; a null at a
  seismometer is weaker than a null at a hydrophone.
* z-scores are relative to each station's own 30-minute background; all ranks are
  empirical over one week and cannot resolve p below about 2e-4 (150 s) or 2e-3
  (20 min).
* Travel times use great-circle paths and a single sound speed with a tolerance;
  bathymetric blockage is not modelled (it can only remove arrivals, not create
  them).
* The KAAM window was fixed from published numbers before the odds were computed,
  but the burst had already been seen in a wider search; the "after trials" figure
  is the one to quote.
* The matched filter needs waveform similarity, so it covers aftershocks within a
  few km of the mainshock hypocentre with a similar mechanism.

## Independent re-runs of other agents' results

Written from the descriptions in the shared log, not from their code.

* `checks/check_r39.py` (log R39, a 34.8 km x 500 m rectangle between survey maps):
  WGS84 geodesics and explicit segment distances instead of UTM + shapely. Nearest
  traced 2018 Site 1 shading 3,416.9 m (claim 3,415.6), nearest old gap polygon
  2,396.2 m (2,395.1), ship tracks 5,269.5 / 11,552.0 / 95,957.7 m (5,267 / 11,547 /
  95,920). Every difference is +0.04 %, the UTM zone 46S grid scale. Reproduced.
* `checks/check_r52.py` (log R52, public sonar tile transparency): own tile
  arithmetic. 11 x 11 windows are fully transparent at contact FE0194 and in the
  strip, fully opaque at FE0196, at zooms 13 and 14. Added: the FE0194 tiles are not
  empty (52 % opaque at zoom 13) and the nearest opaque pixel is 1,487 m away, which
  matches the 1.479 km in log R48. Reproduced.

These confirm arithmetic on public maps and images only; neither says anything
about actual sonar coverage or the aircraft.

## Files

`seis.py` shared geometry and envelopes; `scan.py` arc stack; `controls.py`
earthquake controls; `sensitivity.py` units; `curtin.py` bearing scan;
`fix_test.py` official fix; `kaam.py`, `polar.py`, `aftershock.py` Maldives station;
`minicoy.py` second receiver; `bulletin.py` hydrophone picks from the ISC Bulletin;
`calib.py` AF447 and ARA San Juan; `repeat.py` 2013 reference earthquake; `imos.py` IMOS hydrophone audio; `checks/` re-runs of other agents' results;
`figures.py`, `look.py` plots; `results/` small JSON/CSV outputs (the large `.npy`
matrices are regenerated by `scan.py`); `figs/` figures and quick-look traces.

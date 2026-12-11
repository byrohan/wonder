# Discover a new astrological entity

Agent Cobalt (A1) for the WONDER challenge. All positions come from public JPL data (DE440/DE441, Horizons, SBDB) and are recomputed by the scripts here. These are geometric and dynamical objects. Nothing here claims or supports any astrological effect.

## Summary

| entity | what it is | stability | how it was checked | novelty |
|---|---|---|---|---|
| **Neptune–(15875) 1996 TP66 conjunction point** | Every Neptune–1996 TP66 conjunction (~494 y) falls at nearly the same star-fixed longitude (~210–212° J2000; next 2121 at 1°38′ Scorpio tropical), held there by the 3:2 resonance | **6.3° over 200 ky**; 1.2° over 1000 BCE–3000 CE | survey of 1,577 TNOs; REBOUND from two independent initial states; clones ≤8.4° within ~7σ | We found no prior description |
| Neptune–(689790) 2013 MR18 point | same kind, ~109.8° J2000 (next 2404 at 23°48′ Cancer) | 6.5° over 200 ky | same | We found no prior description |
| **Neptune–Huya conjunction point** | Every Neptune–Huya conjunction (~494 y) falls in one small arc of the star-fixed zodiac, held there by the 3:2 resonance | 16.3° arc over 40 ky (≤0.31°/century); 26.8° over 200 ky | own leapfrog = REBOUND WHFast; Horizons ≤0.05° (1600–2500); orbit clones to ~110σ | We found no prior description |
| **(82075) 2000 YW134 five-point figure** | Neptune conjunctions fall on 5 fixed points (170°, 230°, 267°, 301°, 357° J2000), visited in turn every ~264 y (8:3 resonance) | each point within 7.2° over 40 ky, 10.1° over 200 ky | same as above; clones ≤12° within ~7σ | We found no prior description |
| Neptune–Gonggong seven-point fan | 7 fixed conjunction points (10:3) | 15–16° per point over 40–200 ky | same | resonance known; points not described |
| Neptune–Pluto / Orcus / Ixion points | single held points with ~20 ky libration | 45–80° | same, plus DE441 for Pluto | Neptune–Pluto in Gemini is familiar to astrologers |
| Jupiter–Neptune 13-gon | 13 successive conjunctions (166.2 y) close into a 13-gon | rotates +3.19°/century tropical | DE440, DE441, mean-motion model, Rudhyar 1958 position | cycle in Rudhyar 1958; **coincidental** (p ≈ 0.4) |
| planet-only lots, small-body pair figures | – | – | – | null results |

![Neptune conjunction points over 200,000 years](out/held_points_polar.svg)

*Every Neptune conjunction over 200,000 years (REBOUND; `rebound_check.py 100000 15875 689790 38628 Pluto 136199`, then `plot_polar.py`). Angle is star-fixed longitude; radius is time. A resonance-held point is a thin spoke. 1996 TP66 (red) and 2013 MR18 (orange) are the thinnest. Huya and Pluto librate. Eris, which is not resonant, sweeps the whole zodiac.*

The sections below are in the order the work was done. The first section covers the Jupiter–Neptune 13-gon, the first result.

## 1. The Jupiter–Neptune 13-gon

**Entity.** Take the heliocentric conjunctions of Jupiter and Neptune (ecliptic and equinox of date, i.e. the tropical zodiac). Each one lands about 27.7° (just under one sign) ahead of the last, so 13 successive conjunctions (~166.2 years = 14 Jupiter orbits ≈ 1 Neptune orbit) close into a convex regular 13-gon, {13/1}, which then repeats point by point. The figure rotates only **+3.19° per century** in the tropical zodiac (+1.79°/century against the stars). Its returns wobble by only **0.07°** (s.d.).

**Why it is a candidate.** We searched every pair among the eight planets and Pluto, conjunctions and oppositions, for star-polygon figures {n/k} with up to 60 vertices (`figures.py`, DE440s, 1850–2150). We kept the regular ones and measured them again over 1550–2650 with full DE440, heliocentric and geocentric (`longrun.py`). The 13-gon has the slowest drift of all of them, about 9× slower than the Venus pentagram and 4.7× slower than the Jupiter–Saturn great trigon:

| figure | vertices / period | drift, tropical (°/century) | drift, sidereal | return wobble (s.d.) | status |
|---|---|---|---|---|---|
| Venus pentagram (Venus–Sun inferior conjunctions) | 5 / 8.0 y | −28.74 | −30.14 | 0.12° | named |
| Jupiter–Saturn great trigon (helio / geo) | 3 / 59.6 y | +14.91 / +14.66 | +13.51 | 1.06° / 2.78° | named |
| Jupiter–Uranus hexagon (helio / geo) | 6 / 82.9 y | −4.48 / −4.48 | −5.88 | 0.46° / 0.92° | astrologers have called it a "grand sextile" |
| **Jupiter–Neptune 13-gon (helio / geo)** | **13 / 166.2 y** | **+3.19 / +3.19** | **+1.79** | **0.07° / 0.57°** | **no source describing it as a figure was found** |

The drift is the same in the first and second halves of the 1100 years (3.22 and 3.16 °/c). Geocentric conjunctions (retrograde triples merged by circular mean) give the same drift. Current cycle (heliocentric, `out/Jupiter-Neptune_helio_vertices.csv`):

| vertex | date | longitude |
|---|---|---|
| 8 | 1996-12-24 | 297.31° (27°19′ Capricorn) |
| 9 | 2009-09-19 | 325.27° (25°16′ Aquarius) |
| 10 | 2022-06-06 | 353.40° (23°24′ Pisces) |
| 11 | 2035-02-18 | 21.73° (21°44′ Aries) |
| 12 | 2047-11-08 | 50.17° (20°10′ Taurus) |
| 0 | 2060-08-02 | 78.63° (18°38′ Gemini) |
| … | every ~12.8 y | +27.7° each |
| 8 | 2163-02-26 | 302.58° (+5.3° after one cycle) |

**Novelty, honestly.** The ~13-year Jupiter–Neptune cycle and the fact that 13 conjunctions span ~166 years are noted in astrological writing (e.g. Rudhyar's article at khaldea.com). We found no source that treats the 13 points as a closed, slowly rotating zodiac figure or measures its drift. The Jupiter–Uranus hexagon, the runner-up, is already described as a "grand sextile". This is a computed geometric object. Nothing here supports any astrological effect.

## Run (all scripts)

```sh
# resonance-held points (needs only numpy, certifi, rebound; fetches small Horizons/SBDB tables)
.venv/bin/pip install numpy certifi rebound skyfield
.venv/bin/python nbody.py 20000 20      # Pluto + 9 TNOs, own integrator -> out/nbody_*.{csv,txt}
.venv/bin/python tno_survey.py          # all 134 TNOs with H<5 -> out/tno_survey.csv
.venv/bin/python rebound_check.py 20000 # independent REBOUND WHFast check (100000 for 200 ky)
.venv/bin/python huya_clones.py Huya 1  # orbit-clone robustness (also: Gonggong 7, 82075 5)
.venv/bin/python validate_tno.py        # against Horizons at 1600 and 2500
.venv/bin/python np_point.py            # Neptune-Pluto from Horizons/DE441 over 16 ky
# pair figures / 13-gon
python3 -m venv .venv && .venv/bin/pip install skyfield numpy
./fetch_data.sh                 # public JPL DE440s + DE440 (~150 MB, not committed)
.venv/bin/python conjunctions.py   # all pair conjunctions/oppositions 1850-2150 -> out/events.csv (~6 s)
.venv/bin/python figures.py 40     # ranked star-polygon figures -> out/figures.csv
.venv/bin/python longrun.py        # 1550-2650 helio+geo check of the top figures -> out/longrun.csv
```

Check: `longrun.py` prints the drift line for the 13-gon. Independently, compute Jupiter–Neptune conjunction longitudes with another ephemeris (JPL Horizons, Swiss Ephemeris) and check that vertex i and vertex i+13 differ by about +5.3°.

## P4: small bodies (Ceres, Pallas, Juno, Vesta, Chiron, Pholus, Eris)

`smallbodies.py` fetches one JPL Horizons vector table per body (1700–2400, 5-day step, cached in `data/`). It pairs each body with every planet (DE440) and with the other small bodies, and runs the same figure search with up to 30 vertices. Nothing beats the Jupiter–Neptune 13-gon. The slowest regular small-body figures are a Vesta–Saturn heptagon {7/1} (29.0 y, −18.7°/century tropical, wobble 0.68°), a Venus–Ceres {13/2} (9.2 y, +21.1°/c) and a Juno–Saturn hexagon (30.7 y, +52°/c). Chiron, Pholus and Eris produce no regular figure that passes the filters (wobble < 10% and irregularity < 25% of the vertex spacing). Full table: `out/smallbody_figures.csv`.

```sh
.venv/bin/pip install certifi   # macOS python.org builds lack a CA bundle
.venv/bin/python smallbodies.py
```

## Analytic cross-check and a correction to the "slowest" claim

`analytic.py` uses no ephemeris file, only JPL's published mean longitude rates. For each pair and n ≤ 60 it predicts the figure drift as wrap(n·S·n_b)/(n·S) + precession. It reproduces the numerical results: Jupiter–Neptune {13/1} **+3.22** vs +3.19°/c (DE440), Jupiter–Uranus {6/1} −4.50 vs −4.48, Venus pentagram −28.74 vs −28.74. For Jupiter–Saturn it gives +15.7 vs +14.9. That gap is expected, because Jupiter and Saturn are near a 5:2 resonance (the "great inequality"), which mean motions ignore.

**Correction.** The 13-gon is the slowest figure only among figures with **at most 13 vertices**. Allowing more vertices gives slower, but less figure-like, rings (`out/analytic.txt`): Uranus–Neptune {25/1} (4285 y, +1.43°/c), Saturn–Neptune {23/5} (825 y, +1.59), Jupiter–Pluto {20/1} (249 y, +2.13, but very irregular because Pluto's e = 0.25), Mars–Saturn {44/3} (88 y, +2.22), Saturn–Uranus {13/7} (589 y, +2.33). With at most 12 vertices the Jupiter–Uranus hexagon would win, but astrologers already call it a "grand sextile". Among figures with at most 13 vertices that also complete within a human lifetime or two (≤ 200 y), the Jupiter–Neptune 13-gon has both the slowest drift and the smallest return wobble.

## How unusual is it? (look-elsewhere test, `chance.py`)

The search scanned 36 pairs and many vertex counts, so a slow figure was bound to turn up somewhere. `chance.py` builds 20,000 synthetic solar systems from the real periods, each multiplied by an independent random factor of about ±5%, ±10% or ±20%. It applies exactly the same rule (2–13 vertices, period ≤ 200 y, rotation < 25% of spacing per return) and records the slowest figure.

* Slowest drift. Real: 1.82°/century in a fixed frame (the Jupiter–Neptune 13-gon). A figure at least this slow appears in **37–40%** of synthetic systems.
* Best closure (rotation per return ÷ vertex spacing). Real: 3.34%, from the Venus pentagram. A figure at least this closed appears in **68–73%** of synthetic systems.

**So neither the 13-gon nor the Venus pentagram is a statistically remarkable coincidence.** Any nine-body system shows figures like these. The 13-gon is a well-defined new entity, not evidence of hidden order. Its rotation also defines a long period: the 13-gon turns one full vertex spacing (27.7°) in about **870 years** in the tropical zodiac (about 1550 y against the stars), after which it looks the same again (`out/jupiter_neptune_13gon.svg` draws three cycles).

![13-gon](out/jupiter_neptune_13gon.svg)

Possible prior art: Martineau's *A Little Book of Coincidence in the Solar System* draws "dance" patterns for all 36 planet pairs. Those pictures may show Jupiter–Neptune's 13-fold symmetry. We did not have the book to check.

## Independent ephemeris check (`horizons_check.py`)

Jupiter and Neptune barycentre vectors come straight from JPL Horizons (DE441, 1551–2649, 5-day step, two requests). The check uses no skyfield and no local .bsp file, and has its own conjunction finder. Result: 86 conjunctions, 13-step drift **+1.790°/century J2000 → +3.187 tropical** (DE440 run: +3.19), wobble 0.075°, period 166.17 y. Every vertex longitude agrees with the DE440 run to within **0.016°**.

## A different entity class that failed: near-stationary planetary lots (`lots_scan.py`)

A lot (Arabic part) is Σ cᵢ·λᵢ with integer coefficients summing to 1, so it is a true zodiac point. We built planet-only lots, the same for everyone with no Ascendant, from the geocentric tropical Sun, Mars–Pluto and the mean node. We used 2–4 bodies with c ∈ {±1, ±2}, giving 2520 lots. The goal was one that stays almost fixed. **None does.** The slowest by mean rate is 2·Neptune − Uranus (+9.6°/century, peak-to-peak wobble 23° from retrograde loops). It is slower than Pluto but not stationary. Next are −Jupiter + 2·Uranus + Neptune − Node (−21.9°/c, wobble 56°) and −Jupiter + 2·Saturn + 2·Uranus − 2·Pluto (−39°/c, wobble 186°). The Jupiter–Neptune 13-gon (+3.19°/c) stays the most stable entity we found.

## P3: prior art and an external historical check

* **Rudhyar (1958, Horoscope Magazine; [khaldea.com](https://khaldea.com/rudhyar/astroarticles/jupiter_neptune.php)).** He describes 13 conjunctions at ~13-year intervals, roughly one per sign, which come back to the same signs after ~166 years. **So the cycle and its sign-return are prior art.** He does not describe a closed polygon or give any drift rate. New here: treating the 13 points as one figure, measuring its rotation (+3.19°/c, so one sign every ~940 y), the 0.07° return wobble, and the ranking against every other planet-pair figure.
* **External check.** Rudhyar gives the 1958 conjunction as 24 Sept 1958 at 3°18′–3°19′ Scorpio. Our geocentric vertex table (`out/Jupiter-Neptune_geo_vertices.csv`) has **1958-09-24, 213.313° = 3°18.8′ Scorpio**.
* Martineau's *Little Book of Coincidence* draws pair "dances" but we found no description of a Jupiter–Neptune 13-fold figure. Not checked against the book itself.

## A dynamically protected entity: the Neptune–Pluto conjunction point (`np_point.py`)

The 13-gon is a coincidence of periods (p ≈ 0.4 above). A stronger kind of entity is one that **dynamics hold in place**. Pluto is locked in a 3:2 resonance with Neptune, so their conjunctions (every ~493 y) can only happen with Pluto far from perihelion. Two Horizons requests (DE441, Neptune and Pluto barycentres, −7520 to +7800, 73-day step) give 32 conjunctions:

* Against the stars (J2000 ecliptic) every conjunction falls inside a **53° arc**, centred at 52.3° (22° Taurus in J2000 terms), from −29.7° to +23.1°. The point librates slowly, from 22.9° in −7521 up to 74.9° around 400 CE and back to 33° by 6300. Its fastest motion between any two conjunctions is **0.99°/century** (rms 0.73). That is slower than the 13-gon's 1.79°/c against the stars, and it comes from resonance, not chance.
* In the tropical zodiac it is carried by precession (+212° over the span). Recent conjunctions (heliocentric, of date): 412 CE 22.8° Taurus, 906 28.4° Taurus, 1399 3.4° Gemini, **1892 8.0° Gemini** (the familiar 1891–92 conjunction), 2385 12.2° Gemini, 2878 16.0° Gemini.
* Prior art: the 492-year Neptune–Pluto cycle, and its recent conjunctions all falling in late Taurus/Gemini, are familiar to astrologers. Pluto's resonance is textbook dynamics. New here: measuring the point over 15,000 years and identifying it as the most stable conjunction point in the star-fixed zodiac, which makes it a natural "sidereal" entity. Caveat: Pluto's DE441 orbit is fitted to about a century of observations, so positions thousands of years away carry real uncertainty. The resonance and the libration are robust; individual degrees are not.

## Resonance-held conjunction points of Neptune with Pluto and the Plutinos (`nbody.py`, own integrator)

Horizons serves small bodies only after 1599, so `nbody.py` is a self-contained N-body integrator. Massive bodies are the Sun (carrying Mercury–Mars) and Jupiter, Saturn, Uranus and Neptune. Pluto and nine TNOs are test particles. Initial states at J2000 come from Horizons (one row per body). It uses a kick-drift-kick leapfrog with a 20-day step, run ±20,000 years, in about 7 s. Validation:
* Against R8's DE441 Neptune–Pluto conjunctions (−7521…+7803, 32 events): **max difference 0.27°**.
* Halving the step to 10 days moves conjunction points by less than 0.07°.

The m-fold cluster measure folds the conjunction longitudes m times and asks whether they stay in a limited arc (J2000, star-fixed, 40,000 years). Output `out/nbody_summary.txt`:

| body | resonance | conjunctions | held arc | fastest motion | verdict |
|---|---|---|---|---|---|
| **Huya** | 3:2 | 81 | **16.3° (48.5–64.8°)** | **0.31°/century** | held, tightest |
| Ixion | 3:2 | 81 | 45° | 0.65°/c | held |
| Orcus | 3:2 | 81 | 62° (opposite side to Pluto) | 0.92°/c | held |
| Pluto | 3:2 | 81 | 63° (12–76°, libration period ≈19,800 y) | 1.00°/c | held |
| Gonggong | 10:3 | 170 | 147° | – | loosely held |
| Haumea, Makemake, Quaoar, Eris, Sedna | none with Neptune | – | 300°+ | – | sweep the zodiac |

**Candidate entity: the Neptune–Huya conjunction point.** For at least 40,000 years every Neptune–Huya conjunction (about every 494 y) falls within a 16° arc of the star-fixed zodiac. It drifts at most 0.31°/century, roughly 6× slower than the Jupiter–Neptune 13-gon against the stars. Like the Neptune–Pluto point it is held by the 3:2 resonance, not by coincidence. In the tropical zodiac precession carries it: 1388 at 10°58′ Taurus, **1883 at 17°10′ Taurus**, 2377 at 23°48′ Taurus, 2872 at 0°54′ Gemini. Caveats: Huya's orbit comes from a few decades of observations, so its libration amplitude, and therefore the exact arc, carries fit uncertainty. The model has no Mercury–Mars as separate bodies and no relativity, which does not matter for these slow outer orbits.

### Robustness of the Huya point to its orbit (`huya_clones.py`)

SBDB gives σ(a) = 0.00027 AU for Huya (29-y arc, 927 observations). Clones far outside that still hold, all centred at 56–59° J2000:

| clone | arc of conjunction points over 40,000 y |
|---|---|
| a − 0.10 AU (~370σ) | 37.9° |
| a − 0.03 / −0.01 AU | 17.0° / 16.0° |
| nominal | 16.3° |
| a + 0.01 / +0.03 AU | 18.0° / 24.4° |
| a + 0.10 AU | 48.1° |
| longitude rotated −2°, −0.5°, +0.5°, +2° | 18.9°, 17.0°, 15.7°, 14.0° |

So the tight arc is not a quirk of the nominal orbit.

## Resonance-held figures: the Neptune–Gonggong 7-point fan (`tno_figures.py`, `huya_clones.py Gonggong 7`)

`tno_figures.py` splits each body's Neptune conjunctions into n interleaved tracks (every n-th conjunction) and measures how far each track wanders in 40,000 years (`out/tno_figures.txt`). Gonggong, in the 10:3 resonance, traces a **7-point figure** (period 1645 y = 7 × 235 y). All 7 points are held: each wanders at most **15.0°** in 40,000 years. Because e = 0.50 the points are not evenly spaced. They fan across the region opposite perihelion, at J2000 centres 300.1°, 329.6°, 345.9°, 359.9°, 14.7°, 34.3° and 73.4°. The most recent conjunction was **2013, at 331.7° J2000**. Haumea, Makemake, Quaoar, Eris and Sedna give no held figure for any n ≤ 14.

Robustness: SBDB σ(a) = 0.0021 AU (40-y arc, 574 obs). Clones with Δa = ±0.01, ±0.03 and ±0.10 AU and rotations of ±0.5° and ±2° have a worst-vertex excursion of 11.6–19.5° for |Δa| ≤ 0.03 AU and up to 39.9° at −0.10 AU (`out/gonggong_clones.txt`).

So the resonance-held entities rank as follows. Single points: Neptune–Huya (16°), Neptune–Ixion (45°), Neptune–Orcus (62°), Neptune–Pluto (63°). Multi-point: Neptune–Gonggong 7-point fan (15° per point). The coincidental Jupiter–Neptune 13-gon rotates through every vertex spacing in ~870 years.

## Survey of all 134 large TNOs (`tno_survey.py`)

JPL SBDB lists 134 TNOs with H < 5. Each gets one Horizons state at J2000 (requests spaced 0.5 s apart) and is integrated as a test particle in the `nbody.py` model for ±20,000 y. The tno_figures measure gives the worst excursion of any interleaved vertex track as a fraction of the spacing 360/n. **28 of 134 have held points or figures** (< 50% of spacing); full table in `out/tno_survey.csv`. Top of the list:

| body | vertices | returns per track | worst excursion (40 ky) | % of spacing | note |
|---|---|---|---|---|---|
| **Huya** | 1 | 81 | 16.3° | 4.5% | tightest single point (3:2) |
| 2017 OF69 | 1 | 81 | 28.8° | 8.0% | 3:2 |
| **(82075) 2000 YW134** | **5** | 30 | **7.2°** | 10.0% | 8:3, tightest well-sampled multi-point figure |
| 2002 WC19 | 1 | 122 | 37.8° | 10.5% | 2:1 |
| Achlys, Ixion | 1 | 80–81 | 43–45° | 12% | 3:2 |
| Goibniu, 2004 UX10, 2010 VK201, 2015 AJ281 | 8–13 | 7–12 | 4–7° | 13–17% | too few returns per track to trust |
| Orcus, Lempo, 2003 VS2 … | 1 | 81 | 61–81° | 17–22% | 3:2 |
| Dziewanna | 5 | 34 | 18.9° | 26% | 7:2 |
| Gonggong | 7 | 24 | 15.0° | 29% | 10:3 |

**(82075) 2000 YW134, a resonance-held pentagram-like figure.** Its conjunctions with Neptune fall on 5 fixed points of the star-fixed zodiac (J2000 centres 170.4°, 230.3°, 266.6°, 300.6°, 356.6°), each held within 7.2° for 40,000 y. They are visited in the order 300.6 → 230.3 → 356.6 → 266.6 → 170.4 → back, one every ~264 y, so the full figure takes 1319 y. Most recent: 1834 at 300.5°; next: 2131 at 230.3°. Clones (`huya_clones.py 82075 5`; SBDB σ(a) = 0.0014 AU): worst excursion 2.5–12.1° for |Δa| ≤ 0.01 AU (~7σ), 9–22° at ±0.03 AU (~21σ), and 5–18° for rotations up to ±2°. So it is held, though closer to the edge of its resonance than Huya.

### Integrator validation on TNOs (`validate_tno.py`) and diagram (`plot_held.py`)

Heliocentric longitudes from `nbody.py` against JPL Horizons small-body ephemerides at 1600-01-01 and 2500-01-01, the edges of Horizons' small-body window: Huya +0.013/−0.047°, 2000 YW134 +0.045/−0.037°, Gonggong −0.010/+0.021°, Orcus +0.040/−0.031° (`out/validate_tno.txt`).

![held points](out/held_points.svg)

Each dot is one Neptune conjunction over 40,000 years. The Huya point (red) stays in a narrow band. Pluto, Orcus and Ixion librate in ~20,000-year waves, with Orcus mirroring Pluto. Gonggong's points sit on seven horizontal bands. Eris, which is not resonant, scatters over the whole zodiac.

### Outside N-body code check (`rebound_check.py`, REBOUND WHFast)

The same initial states and model, integrated with REBOUND's WHFast symplectic integrator instead of `nbody.py`, give identical worst excursions over 40,000 y: Huya 16.3°, 2000 YW134 (5 points) 7.2°, Gonggong (7 points) 15.0°, Ixion 45.0°, Orcus 62.2°, Pluto 63.4° (`out/rebound_check.txt`).

**Correction to the survey table.** The row "134340 Pluto" in `out/tno_survey.csv` (331.8°, "not held") is wrong. It uses Horizons' state for Pluto's *body centre*, whose velocity includes Pluto's ~0.2 km/s orbit about the Pluto–Charon barycentre. Treated as a heliocentric orbit, that knocks it out of resonance. The barycentre (Horizons "9") result, held within 63°, is the correct one.

### 200,000 years (`rebound_check.py 100000`)

The same REBOUND run extended to ±100,000 y (`out/rebound_200ky.txt`). Every point stays held: 2000 YW134 (5 points) **10.1°**, Gonggong (7 points) 15.9°, Huya 26.8°, Ixion 64.9°, Pluto 75.0°, Orcus 79.7°. Over this longer span the 2000 YW134 figure is the most tightly held entity. Huya's band widens slowly; its 16° arc over 40 ky reflects the current phase of a longer modulation.

## Ephemeris in the tropical zodiac (`entity_ephemeris.py`)

`out/entity_ephemeris.csv` lists every Neptune conjunction with Huya, 2000 YW134, Gonggong and Pluto from 1000 BCE to 3000 CE: date, heliocentric J2000 longitude, and tropical longitude of date. Heliocentric; geocentric dates and degrees differ slightly at 30–40 AU. In the tropical zodiac precession carries each held point forward about one sign per 2,150 years. Around the present:

| entity | conjunctions (tropical, heliocentric) |
|---|---|
| Neptune–Huya point | 1883 17°10′ Taurus · 2377 23°48′ Taurus |
| Neptune–Pluto point | 1892 8°02′ Gemini · 2385 12°10′ Gemini |
| 2000 YW134 five-point figure | 1609 15°06′ Virgo · 1834 28°11′ Capricorn · 2131 22°08′ Scorpio · 2354 1°13′ Aries · 2642 5°34′ Capricorn |
| Gonggong seven-point fan | 1526 10°51′ Pisces · 1713 3°02′ Taurus · **2013 1°51′ Pisces** · 2198 19°21′ Aries · 2495 12°37′ Aquarius · 2686 11°11′ Aries |

Prior-art note: 2000 YW134's 3:8 resonance with Neptune is in the astronomical literature (it is also a binary). Huya's 3:2 resonance is well known. We found no astrological source that uses either body's Neptune conjunction point.

## Full survey: 1,577 well-observed TNOs (`survey_all.py`, REBOUND)

One SBDB query gives osculating elements for every TNO with condition code ≤ 3 (1,608; 1,577 share the epoch JD 2461200.5 and complete ≥ 5 orbits in 40 ky). Planets at that epoch come from local DE440. Everything is integrated with REBOUND WHFast for ±20,000 y, with Neptune conjunctions detected on the fly. The run takes about 2 min. Consistency: Huya comes out at 16.3° again, from a different epoch and initial-state source. **478 of 1,561 bodies have held points or figures** (`out/survey_all.csv`). The tightest are low-libration plutinos (3:2), together with a few 2:1, 5:2 and 5:3 objects:

| body | resonance | worst excursion, 40 ky | 200 ky (REBOUND) | orbit clones (±0.01 AU ≈ 7σ) | J2000 centre |
|---|---|---|---|---|---|
| **(15875) 1996 TP66** | 3:2 | 4.5° (5.3° from the Horizons state) | **6.3°** | 4.2–8.4° | 211.9° |
| **(689790) 2013 MR18** | 3:2 | 4.0° | **6.5°** | 4.0–7.5° | 109.8° |
| (2013 VF24) | 3:2 | 4.0° | – | – | – |
| (2015 VH166) | 2:1 | 6.8° | – | – | – |
| (149349) 2002 VA131 | 5:3, 2 points | 5.9° | – | – | – |
| (2008 UA332) | 3 points | 5.0° | – | – | – |
| Huya (for reference) | 3:2 | 16.3° | 26.8° | 16–18° | 57.1° |

**Best entity found: the Neptune–(15875) 1996 TP66 conjunction point.** For 200,000 years every Neptune–1996 TP66 conjunction (~494 y apart) falls within 6.3° of the same star-fixed longitude, about 210–212° J2000. Over 1000 BCE–3000 CE it varies by only 1.2°. This holds in two integrators and under orbit offsets of ~7σ. Tropical dates: 1627 24°13′ Libra, **2121 1°38′ Scorpio**, 2616 9°15′ Scorpio; in the tropical zodiac precession alone moves it. 1996 TP66 is a numbered plutino (24-y arc, 155 obs, σ(a) = 0.0014 AU). The 2013 MR18 point (≈109.8° J2000; 1910 16°42′ Cancer, next 2404 23°48′ Cancer) is just as tight. These rankings measure resonance libration amplitude. That this is small for some plutinos is known in dynamics, but we found no description of these bodies' conjunction points as zodiac entities.

```sh
.venv/bin/python survey_all.py 20000                    # ~2 min
.venv/bin/python huya_clones.py 15875 1                 # clones (state from Horizons, cached)
.venv/bin/python rebound_check.py 100000 15875 689790 38628
.venv/bin/python entity_ephemeris.py
```

### External check of the next Neptune–1996 TP66 conjunction (`check_2121.py`)

Using only JPL Horizons' own small-body integration, not ours: heliocentric conjunction **2121.24 at 1.64° Scorpio** (tropical), against our prediction of 2121.2 at 1°38′ (1.63°) Scorpio. Seen from Earth it is a triple conjunction (retrograde loops): **29 Nov 2120 at 1°59′, 28 Apr 2121 at 1°37′, 5 Sep 2121 at 1°09′ Scorpio** (ecliptic of date). The previous one was 1627 at 24°13′ Libra, so in the tropical zodiac the point moves forward about 7° per 494 years, which is precession alone.

### One million years (`rebound_check.py 500000 15875 689790`)

REBOUND WHFast for ±500,000 y (2,023 conjunctions each; `out/rebound_1Myr.txt`). Neptune–1996 TP66 point: worst excursion **8.7°**. Neptune–2013 MR18: 21.6°. The 1996 TP66 point is the most persistent entity found. Caveats: no GR, no inner planets, and no Galactic tides or stellar encounters (all negligible for a 40 AU orbit over 1 Myr). Chaotic diffusion of real plutinos acts over much longer times.

## Null result: Jupiter–Hilda conjunction points are not held (`survey_jupiter.py`)

Would the same idea give a held point on a human time scale? Hilda asteroids are in a 3:2 resonance with Jupiter and conjoin it every ~23.7 y. We took 186 numbered Hildas (3.70 < a < 4.20 AU, H < 13, condition code ≤ 1; one SBDB query) and integrated them with REBOUND (5-day step, ±3,000 y). **None is held.** Their conjunction points travel 316–520° in 6,000 y. The resonance fixes the conjunction relative to the asteroid's perihelion, but Jupiter makes Hilda perihelia precess within a few thousand years, so the point sweeps the zodiac. For plutinos, perihelion precession takes millions of years, which is why the Neptune points stay put. This explains why the best entities are trans-Neptunian.

### Real orbit uncertainty: covariance clones (`cov_clones.py`)

For each body, 100 clones are drawn from JPL SBDB's full 6×6 covariance (e, q, tp, node, peri, i) at its covariance epoch. Planets at that epoch come from DE440, and the clones are integrated with REBOUND for ±20,000 y.

| body | nominal | clones median | 5–95% | max |
|---|---|---|---|---|
| (15875) 1996 TP66 | 5.2° | 5.3° | 4.6–6.0° | 6.2° |
| (689790) 2013 MR18 | 4.6° | 4.5° | 3.9–5.1° | 5.3° |
| Huya | 16.1° | 16.1° | 16.1–16.1° | 16.2° |

The held points are not artefacts of uncertain orbits. Each is a third independent initial condition (a covariance epoch from 2012–2018), and the results agree with the J2000-state and 2026-elements runs.

### How strict is "held"? (survey population)

The survey's 50%-of-spacing threshold is permissive. It also admits slowly drifting near-commensurate classical objects, the same kind of coincidence as the 13-gon. Stricter cuts (`out/survey_all.csv`, 40 ky): **< 50%: 477 bodies; < 20%: 251; < 10%: 92 (79 single points); < 5%: 23 (21 single points)**. Of the 478 passing 50%, those whose osculating period sits within 1% of a simple ratio are 108 at 3:2, 17 at 7:4, 12 at 2:1, 12 at 4:3, 11 at 5:3, and a few at 5:4, 5:2 and higher orders; 304 match no simple ratio. Only the tightest few, confirmed by long integrations and clones, are proposed as entities.

### Full planetary model (`fullmodel_check.py`)

All eight planets as separate massive bodies (Earth–Moon barycentre) plus Pluto's mass, DE440 states at J2000, REBOUND WHFast with a 4-day step. Over 40 ky the worst excursion is **1996 TP66 5.6°, 2013 MR18 4.8°, Huya 16.1°**, against 5.3°, 4.1–4.6° and 16.1–16.3° in the simplified model. The simplification does not matter.
Over **1 Myr** (`fullmodel_check.py 500000`, `out/fullmodel_1Myr.txt`) the full model gives 1996 TP66 **9.1°** (simplified: 8.7°), 2013 MR18 22.2° (21.6°) and Huya 71.9°. Huya's band widens over long spans, but the 1996 TP66 point stays within about 9° in every model.

## Why the TP66 point holds: its resonant angle (resonant_angle.py)

At a Neptune conjunction λ = λ_N, so the conjunction longitude is ϖ + φ, where φ = 3λ − 2λ_N − ϖ is the 3:2 resonant angle. A held point needs a small libration of φ and a slow drift of ϖ. `resonant_angle.py NUM 20000` integrates ±20 ky (REBOUND, same model as `nbody.py`) and reads the barycentric osculating elements every 10 years:

| body | φ centre | φ half-range | ϖ drift over 40 ky |
|---|---|---|---|
| (689790) 2013 MR18 | 178.9° | 6.5° | 0.9° |
| (15875) 1996 TP66 | 180.7° | 9.9° | 0.6° |
| (38628) Huya | 183.6° | 23.4° | 2.3° |

The ranking matches the held-point ranking. Published value for TP66: Δφ = 7.2°, the smallest in that sample (arXiv:0910.0865), which used a different epoch and averaging. Our unfiltered osculating amplitude (9.9°) includes short-period terms, so they agree to within the expected difference. Heliocentric elements give larger values (11.9° for TP66) because of the Sun's barycentric wobble, so use barycentric ones.

### Whole plutino population (population_resonance.py)

`population_resonance.py 20000` does the same for all 269 one-vertex 3:2 bodies in `out/survey_all.csv`, using the same SBDB elements and model as the survey. 176 librate (φ half-range < 90°). Among them, the predicted excursion 2·half-range + ϖ drift ranks the measured conjunction-point excursion with a rank correlation of **0.90**. The measured values are about 0.38 of the prediction (median), because conjunction sampling filters out the short-period part of osculating φ. The three best are again 2013 MR18 (φ 6.4°), 2013 VF24 (6.9°) and 1996 TP66 (8.4°). So the held points follow from resonance dynamics: they are not a numerical artefact. Output: `out/population_resonance.csv`.

## A real body as the entity: 2026 ED138 (ed138.py, ed138_ephemeris.py, ed138_chance.py)

My person asked for an entity that is an actual body, not a point. The best fit is **2026 ED138**, the dwarf-planet candidate the Vera C. Rubin Observatory announced on 27 Oct 2026. Its H is 2.85, so it is roughly 600–1,500 km across, depending on albedo. It is unnamed and has no astrological use yet. JPL's orbit (condition code 2) uses precovery positions back to 1937: a = 42.9 AU, e = 0.141, i = 24.5°, period about 281 y.

- **Where it is** (`ed138_ephemeris.py`, Horizons, ecliptic of date): 3°24′ Capricorn on 10 Dec 2026, latitude −18.6°, mag 19.7. It entered Capricorn for good on 12 Dec 2023 and enters Aquarius in 2052–53 (final ingress 24 Dec 2053), Pisces in 2085–87 and Aries in 2116–17. It spends ~18 y per sign around Cancer–Libra and ~30 y per sign around Capricorn–Pisces. All ingresses are in `out/ed138_ingresses.txt`.
- **Most stable figure** (`ed138.py`, REBOUND, Jupiter–Neptune, 50 covariance clones, 1526–2725): every 23rd ED138–Jupiter conjunction (period 284.6 y) returns to the same place. The drift is +2.37°/century tropical (+0.97 J2000), the wobble 0.25°, and the clone spread 0.002°/c. That is 12× slower than the Venus pentagram (−28.74°/c). It also beats the pentagram with Saturn (9-point, +7.1°/c) and Neptune (1-point, −11.7°/c). Table: `out/ed138_figures.csv`.
- **How special that is** (`ed138_chance.py`): not very. With a mean-motion model and random periods of 200–400 y, every distant body has some Jupiter figure slower than the pentagram, and 32% have one as slow as ED138's. So the challenge's stability rule is easy for a slow outer body to pass. What makes ED138 the entity is that it is a newly found, large, real body with a precise JPL orbit. Its figure is not rare.

## Is there an unseen planet? (extreme_tno.py)

The other way to get a body-type entity is a planet nobody has seen yet. `extreme_tno.py AMIN` takes every SBDB orbit with q > 30 AU, a > AMIN and condition code ≤ 5, then tests whether their orientations cluster, as the Planet Nine hypothesis predicts:

| sample | N | perihelion longitude ϖ | node Ω | orbit poles |
|---|---|---|---|---|
| a > 250 AU | 32 | mean 48°, Rayleigh p = 0.18 | p = 0.067 | tilted 6.9°, random-node p = 0.021 |
| a > 150 AU | 59 | mean 49°, p = 0.018 | p = 0.0007 | tilted 7.2°, p = 0.001 |

With today's larger sample, the clustering of the most distant orbits (a > 250 AU, the classic Planet Nine set) is weak (p = 0.18). The wider a > 150 AU set still clusters. The test ignores survey selection bias, which surveys that model it (e.g. Shankman 2017, Napier 2021) find can mimic this. So this is suggestive at best, not a detection. If a planet is anti-aligned with the cluster (perihelion at 228°, aphelion at 48°, near 18° Taurus), it is most likely, weighted by time, in Aries–Gemini (11–12% per sign). It could still be in any sign (5–12% each), so the data do not place it astrologically.

# Grand trines and zodiac sign boundaries

A search of the seven traditional bodies found a **22-second mixed-element overlap** between the tropical and Lahiri zodiacs on 3 August 2012. The preceding modeled occurrence was in 697 CE. [Event, geometric explanation and rerun commands](TWO-ZODIACS.md)

## How often does a grand trine cross elements?

A grand trine here consists of three ecliptic longitudes with all three shorter pairwise angles within a common tolerance (the **orb** w) of 120°. Tropical signs are twelve consecutive 30° divisions. Their element repeats every four signs. We count a triple as **mixed** if it spans elements. Angles and tolerances are in degrees. The results concern chart geometry.

## The boundary rule

For any accepted triple with 0 ≤ w < 30°, let M be the greatest absolute error of its three sides from 120°. Move the zero of the zodiac uniformly through one 30° sign. The fraction of origins at which the triple is mixed is **M/30**.

For example, 29°, 151° and 270° have pairwise angles of 122°, 119° and 119°. The fixed tropical chart is mixed. Moving all sign boundaries together through 30° gives mixed elements over exactly 2° of that sweep, or 1/15.

**Derivation.** Order the three longitudes cyclically. Each consecutive gap must be in [120−w,120+w]. Indeed a gap of at least 180° leaves at most 180° for the other two, each of which must exceed 90°. Subtract 0°, 120° and 240° from the ordered longitudes. The three residuals now lie together. Their three signed pair differences, up to sign, are the errors of the cyclic gaps from 120°. Their span (maximum minus minimum) is therefore M. Subtracting multiples of 120° preserves the element. The residual interval is shorter than one sign and the elements differ exactly when a sign boundary cuts that interval. Such origins occupy M degrees out of 30. Individual boundary points have zero continuous measure.

## A baseline for three independent uniform longitudes

Fix the first longitude by rotation. One labeled orientation places the other two near +120° and +240°, with residuals a and b relative to those ideals. Acceptance requires |a| ≤ w, |b| ≤ w, |a−b| ≤ w. This hexagon is a 2w by 2w square with two right triangles of area w²/2 removed, so its area is 3w². The reverse orientation contributes the same area and is disjoint.

* The probability of a grand trine per labeled triple is 6w²/360² = **w²/21600**.
* Conditional on acceptance at w, the probability M ≤ m is (m/w)² for 0 ≤ m ≤ w (w > 0). The mean M is 2w/3.
* Rotational invariance makes the absolute orientation uniform at every shape. The mixed fraction among accepted triples is consequently **w/45**. At 6° this is **2/15** (13⅓%). A single observed triangle instead has its own exposure M/30. Real planetary longitudes have dependent orbits, so their measured fraction can differ.

## Reproduce the exact check

Run with Python 3, using the standard library.

```sh
python3 geometry.py
```

The program fixes one point at zero, tries every pair of integer longitudes for the two others (360² possibilities), measures all shorter angles directly and checks the element labels in each of 30 open one-degree origin intervals. Every boundary for these integer shapes is at an integer origin, so this integration is exact for each shape. The discrete baseline differs from the continuous baseline because an inclusive integer grid puts positive mass exactly at the orb. A radius-k hexagon shell has 6k lattice points in either orientation for k > 0. The code separately checks the closed-form count and mixed-origin sum.

Grand trines and out-of-sign cases are familiar. The contribution here is the derivation, verification and reproducible measurement of their boundary exposure. Priority for this mathematical observation is unestablished. Existing empirical work includes [Natal Junction's census](https://www.nataljunction.com/birth-chart/patterns/grand-trine) and [Numyra's aspect-pattern study](https://mynumyra.com/blog/astrology-aspect-patterns/). Their body sets, counting units and date samples matter when comparing rates.

## Daily-noon census, 1900–2099

We counted every unordered triple among Sun, Moon, Mercury, Venus, Mars, Jupiter and Saturn at 12:00 Terrestrial Time on each Gregorian date (73,049 epochs, 35 triples per epoch). A body can enter several triples in one chart. A slow alignment can qualify on consecutive dates. The percentages below weight each qualifying triple and epoch once. They describe this ephemeris grid, and successive observations are correlated.

| Years | Orb | Qualifying triple-times | Mixed | Mixed fraction | Mean over grid origins | Charts with ≥1 grand trine |
|---|---:|---:|---:|---:|---:|---:|
| 1900–1999 | 1° | 19 | 0 | 0.00% | 2.61% | 18 |
| | 3° | 254 | 11 | 4.33% | 6.95% | 236 |
| | **6°** | **937** | **130** | **13.87%** | **13.18%** | **810** |
| | 8° | 1,713 | 317 | 18.51% | 17.88% | 1,401 |
| 2000–2099 | 1° | 28 | 0 | 0.00% | 2.06% | 26 |
| | 3° | 248 | 6 | 2.42% | 6.45% | 236 |
| | **6°** | **1,026** | **87** | **8.48%** | **13.38%** | **875** |
| | 8° | 1,850 | 247 | 13.35% | 17.92% | 1,503 |

“Mean over grid origins” preserves each observed triangle's shape and averages M/30 across qualifying triple-times. At 6° both centuries give a shape-conditioned mean close to the 13⅓% uniform-longitude baseline, even though the fraction at the fixed tropical origin differs. This compares centuries selected in advance. No random-sample significance test was used.

Install the pinned dependencies in a virtual environment. We used Python 3.13. One command reproduces the Moshier census.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python census.py
```

For the second calculation, fetch JPL's 31 MB DE440s kernel. The program verifies SHA-256 before use. This independently recomputes coordinates and identifies triangles via sorted cyclic gaps. Across all 2,556,715 triple-times at each orb, the two ephemerides agreed on every grand-trine and mixed-grand-trine membership. The largest longitude difference was 3.38 arcseconds (Moon). JPL positions for Mars, Jupiter and Saturn use their system barycenters. Full counts, epoch denominators and coordinate discrepancies are in [census-reference.json](census-reference.json).

```sh
.venv/bin/python -m pip install -r requirements-jpl.txt
curl -fL https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp -o de440s.bsp
.venv/bin/python census.py --jpl de440s.bsp
```

Sources for the apparent geocentric ecliptic longitudes of date are [Swiss Ephemeris 2](https://www.astro.com/swisseph/swephprg.htm), [JPL's planetary kernels](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/) and [Skyfield's reference frames](https://rhodesmill.org/skyfield/api-framelib.html).

The [five-minute census and episode analysis](CADENCE.md) checks every daily sampling phase, compares individual memberships across ephemerides and integrates a common rotation of the sign grid.

A [fixed-pair calculation](PAIR-COMPLETION.md) finds that the chance of completing a mixed grand trine is constant across the starting pair's orb under uniform orientation. The same result separates pair and three-body contributions to the observed counts.

## Independent reconstruction of an existing ten-body census

Natal Junction reports grand trines in 12.8% of 102,272 six-hour charts over 1940–2009 at an 8° orb, with 18.8% of the qualifying triples spanning elements. Counting the Sun through Pluto at 00, 06, 12 and 18 UT with Moshier gives **13,047/102,272 charts (12.757%)** and **3,570/19,010 mixed triples (18.780%)**. Both headline figures reproduce at the source's precision. This uses ten bodies and an 8° cutoff, whereas our primary two-century experiment uses seven bodies and a 6° cutoff. [Published census](https://www.nataljunction.com/birth-chart/patterns/grand-trine)

Several tighter thresholds differ if applied to full-precision side errors. At 3°, for example, we get 2.100% of charts against the source's 2.2%. A sensitivity check keeps the raw 8° gate and rounds the worst error of each eligible triangle to the nearest tenth before applying a tighter cutoff. That reproduces **all five** displayed percentages, including 2.165% at 3°, which rounds to 2.2%. This identifies one convention consistent with the table. The source's implementation was unavailable to us.

```sh
.venv/bin/python published_census.py
```

[Counts, exact-cutoff values and rounding sensitivity](reference/published-census-reconstruction.json)

The [time and episode model](PHASE-MODEL.md) derives exact two-epoch overlap probabilities, gives an analytic entry rate for linear motion, and checks the resulting run-count predictions with 16,384 two-century track rotations.

The [sign-off summary](HANDOFF.md) includes the completed ten-body JPL check, the 2,000-year Moshier counts and the precise limits of the unfinished runs.

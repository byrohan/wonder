# A 22-second grand trine after a gap of nearly 1,315 years

On **3 August 2012**, the Moon, Venus and Saturn formed a grand trine that spanned two elements under both the tropical and Lahiri sidereal sign grids. With a 6° tolerance on each side, the overlap lasted about **22 seconds**. Searching the seven traditional bodies places the preceding occurrence on **14 September 697 CE**, involving the Moon, Mars and Saturn. A five-minute grid misses the 2012 event and advances the apparent return to October 2031.

We apply the modern Swiss Ephemeris traditional Lahiri convention retrospectively. A grand trine requires all three pairwise ecliptic longitude separations to be within 6° of 120°. A triple is mixed if its three sign numbers do not all have the same remainder modulo four. The seven bodies are Sun, Moon, Mercury, Venus, Mars, Jupiter and Saturn. All dates use the proleptic Gregorian calendar and Terrestrial Time (TT).

![The separation of sign boundaries through time, and the two angular limits defining the 2012 overlap](reference/two-zodiacs.png)

## Why most of the gap is geometrically forced

Let M be the worst side error of a qualifying triple. Subtract multiples of 120° to bring its corners into one residual interval of width M. The triple is mixed if a sign boundary falls in that interval. To be mixed in both zodiacs, it must contain a boundary from **each** grid. Let d be the distance between the two nearest boundary sets, reducing the difference in sign-grid origins modulo 30° and folding it into [0°,15°].

For an orb w≤15°, a triple with **M≤d cannot be mixed in both grids**. Under a uniform common rotation, the joint mixed fraction for any fixed triple is max(M−d,0)/30: it is the intersection length of two M-degree arcs, divided by 30. For three independent uniform longitudes conditional on acceptance at w, integrating over the distribution of M gives

```text
P(mixed in both | accepted) = (w/45)(1−r)²(1+r/2),
r = min(d/w, 1).
```

At 6°, exclusion holds whenever the two sets of sign boundaries are at least 6° apart. Swiss Ephemeris 2.10's nutation-inclusive Lahiri offset places the model crossings on **15 May 718** and **5 December 2009**. Within that interval the geometry excludes simultaneous mixing for any choice of three bodies. Outside it, simultaneous mixing becomes possible, and the trajectories determine whether it occurs. The seven-body event gap is about 480,252 days.

## What happened in 2012

| Body | Tropical longitude | Tropical sign | Lahiri longitude | Lahiri sign |
|---|---:|---|---:|---|
| Moon | 330.001680° | Pisces (water) | 305.964079° | Aquarius (air) |
| Venus | 86.524407° | Gemini (air) | 62.486806° | Gemini (air) |
| Saturn system barycenter | 204.003405° | Libra (air) | 179.965804° | Virgo (earth) |

These are JPL DE440s and Skyfield positions at 13:59:17 TT. The Moon had just crossed 330°, putting it in a different tropical element from Venus and Saturn. About 22 seconds after that crossing, the Moon–Saturn angle exceeded 126° and the triple lost its 6° grand-trine classification. The two sides involving Venus remained within tolerance. The next sampled seven-body occurrence is the Moon, Venus and Mars on **2 October 2031**, approximately 10:30–11:00 TT.

At the 2012 midpoint, JPL Horizons gave a maximum side error of **5.998276°**, versus 5.998275° from the local calculation. At the 697 midpoint Horizons also gave mixed elements in both grids. Horizons' quantity 31 uses its own apparent ecliptic-of-date convention. The calculations share JPL orbital solutions, so this checks the coordinate calculation and time handling rather than supplying independent observations. [Horizons observer quantities](https://ssd.jpl.nasa.gov/horizons/manual.html) · [Swiss Ephemeris ayanamsha interface](https://www.astro.com/swisseph/swephprg.htm)

## Search and checks

* **Exact geometry.** Directly rotated sign labels agreed with max(M−d,0)/30 on 3,937 shape–offset cases. The grid includes half-degree offsets and exact integration over all phase intervals.
* **Whole-second census.** For each year from 675 through 2049, an hourly search removes geometrically impossible configurations, refines plausible hours to minutes, then evaluates every second in plausible minutes. JPL DE441 (historical period) and DE440s (modern period) find the 2012 event at 13:59:07–13:59:28 TT inclusive. A separate Moshier calculation finds 13:59:06–13:59:27. Both identify the same preceding triple and day in 697.
* **Continuous-time check.** A separate adaptive solver expands and contracts the possible residual intervals around each interval midpoint. It either excludes the entire time interval, classifies it throughout, or bisects it. It stops subdividing at a width of 0.02 seconds. Under the stated speed bounds, all possible events across the 1,375-year scan lie in 12 time intervals per model. Every interval contains a guaranteed overlap and a sampled event. There are no unresolved candidate intervals in the intervening 697–2012 gap. The 2012 duration lies between 21.7666 and 21.9178 seconds in the JPL calculation and between 21.6018 and 21.7530 seconds in Moshier.
* **Motion assumptions.** The interval enclosures assume that no considered body moves more than 2° per hour in apparent geocentric longitude and that the grid offset moves less than 0.001° per hour. A numerical margin of 0.0000001° is included. An independent Moshier audit sampled 12,053,016 hourly epochs. The largest sampled longitude speed was 0.6416°/hour (Moon), and the largest measured one-hour grid displacement was 0.00000445°. This numerical check supports the margins while leaving the continuous enclosures conditional on those bounds. The claims use the stated longitude convention, body set and orb.
* **Five-minute cross-check.** A separate candidate rule starts from the wider 8° catalog. A currently uniform triple can become mixed only if a body approaches a sign boundary. This scan checked 1,413,600 candidate JPL triple-seconds in 675–720 and 480,300 in 2008–2032. It matched all eight event intervals from the hourly search in those periods, including both ends of the long gap.

## Reproduce

The default rerun uses the built-in Moshier ephemeris. The JPL option also needs the public 1.65 GB long-range kernel and 31 MB short-range kernel. Intermediate year files let either calculation resume.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce_gap.py gap-work --model moshier
```

```sh
.venv/bin/python -m pip install -r requirements-jpl.txt
.venv/bin/python reproduce_gap.py gap-work --model both --download
.venv/bin/python speed_audit.py
python3 horizons_check.py --bodies Moon Venus Saturn 2012-08-03T13:59:17
python3 horizons_check.py --bodies Moon Mars Saturn 0697-09-14T13:43:17
```

[All enclosed intervals, positions and model discrepancies](reference/dual-grid-enclosures.json) · [Modeled grid crossings](reference/grid-separation.json) · [Horizons in 2012](reference/horizons-2012.json) · [Horizons in 697](reference/horizons-0697.json)

[Independent catalog-screen results](reference/dual-catalog-crosscheck.json) · [Hourly speed audit](reference/speed-audit.json)

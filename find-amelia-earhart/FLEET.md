# A search gap that a small change of current can close

**A conditional result about the search, not a proposed wreck location.** Start with a hypothetical floating object at 20:13 GMT on July 2. If it begins **110–143 nautical miles toward 337° from Howland** and moves within the three current estimates below, it falls outside all seven reconstructed ship corridors and all 12 Lexington flight areas through the end of the carrier flights. This remains true when including darkness, all reported flight times and specific position margins. Other velocities can close the gap. Nothing shows that an object started there, floated or followed any of these velocities.

![Projection of ship and flight opportunities onto the initial line and sensitivity of the gap to drift](reach.png)

### Reproduce

In this directory use Python 3.10+, curl and Shapely 2.1+ with GEOS 3.10+. The scripts fetch seven small public navigation PDFs, verify SHA-256 digests and use our digitized flight polygons. They do not download the buoy or wind archives. To inspect the original flight sources separately run `python3 fetch.py navy maps`.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt 'shapely>=2.1' scipy pymupdf numcodecs
python3 fleet.py
python3 reachable.py
python3 certify.py
python3 draw_reach.py
```

### What the model includes

* Take the [Jacobson navigation tables](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/JacobsonDB.html) for Itasca, Swan, Colorado, Lexington, Lamson, Drayton and Cushing. Use each time-stamped position, not just starred fixes. Use only rows with coordinates. Use Greenwich times, longitude unwrapped at 180°, and linear interpolation. Itasca's table starts with a position at 23:30 GMT. For departure at 22:10 through that first fix I use the [R4 log28 track](README.md). The code checks 2,332 legs during the study interval. Individual routes stop at the last supplied position or the end of the study, whichever comes first.
* Use the local NM plane of the [Lexington chart study](LEXINGTON.md). The signed line goes through the [R25 reference position](CROSSING.md) at 00.8067°N 176.6167°W. Treat 337° as true. Neither the reference nor the release time is a claim about the actual last position. The endpoints in this grid are 2.4943°N 177.3330°W and 3.0006°N 177.5479°W. The 131 NM example is 2.8165°N 177.4698°W. The extra digits facilitate numerical checks only.
* The geometric test gives **every ship 7 NM reach even at night and in transit**, then adds 3 NM for position uncertainty, 10 NM for Swan. These are scenarios inspired by the [navigation notes, p.1](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/NAVEXPLA.PDF), not guaranteed bounds on historical error or sighting range. Give every Lexington flight the entire chart outline at every instant in its reported operating window plus 3 NM. The final window closes at 16:48 ship time July 18, 04:18 GMT July 19. Where other analyses of the same tracks split day and night, daylight is a 06:00–18:00 local mean solar clock approximation. The proof here uses both.
* Scope is limited to these seven route tables and Lexington aviation. This is not a reconstruction of every vessel, land observer or aircraft. For instance the merchantman Moorby was reported in the northern area ([MSG9 pp.29, 35, 64–65](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG9.PDF#page=29)). Its full route, the interrupted PBY flight and Colorado's aircraft are not included. The results cannot exclude other search opportunities.
* Allow velocities anywhere inside the triangle formed by the [navigator's reported mean and two recalculations](CURRENT.md). These are 0.45 kt at 314°, 0.45117 at 317.18° and 0.27713 at 312.10°. Direction is the set toward which an object moves. These related summaries from a later period do **not** constrain the true current to this small region. Applying them from July 2 onward is a deliberate sensitivity experiment. There is no independent object windage in the base test.

### Two ways to test all times and all permitted motions

Denote the velocity triangle by K. Even if the speed and direction change continuously, the displacement after t hours is in tK because the time-averaged velocity is still in K. The same argument applies to K enlarged by a disk or a segment representing additional velocity.

1. **Construct the area of possible starting positions.** If a ship travels from position A at time a to B at time b, its reverse-swept area before adding a radius is the convex hull of A − aK and B − bK. Linear time interpolation and convexity give both inclusions. For a flight, triangulate its nonconvex outline. For each triangle take the convex hull of all vertices shifted by −aK and −bK. This permits any point to be visited at any time. Buffer and union the parts, then intersect with the line. The plot uses slightly oversized polygonal approximations for curved buffers and disks. Endpoints are rounded.
2. **Check separation independently of polygon clipping.** In `certify.py`, take one projected direction per leg or flight. Subtract the extreme candidate starting positions and all extreme displacements from every observation vertex at the appropriate endpoint times. If the minimum dot product exceeds the reach and error allowance along even one unit direction, the sets are separated. For added arbitrary speed e subtract another t × e at each time. It is enough to test endpoints, because for fixed extreme velocities the differences are affine in time. A coarse search for separating normals can fail to prove a gap, but cannot create one. This check uses even the convex hull of each flight outline. The inputs are shared with the first method.

The weakest separation on the 110–143 NM interval is **3.266 NM beyond the nominal outline** of the July 15 afternoon flight. For Itasca it is at least **3.430 NM beyond the nominal 7 NM radius**. Both exceed the 3 NM margins. The nearest Itasca constraint is around July 5 23:30–July 6 00:30 GMT. Swan has over 130 NM additional separation. The same method proves that **every starting point in a radius of 7 NM about +131 NM** still misses under the stated assumptions. Pre-margin clearance there exceeds 10.6 NM. With an extra velocity of up to 0.02 kt in any direction, the narrower 130–140 NM interval still clears the margins.

### Why this should not be treated as a localization

For a single starting point at +131 NM, use the nominal 7 NM ship radius and original chart outlines **without** the extra position margins. The smallest additional speed budget in any direction that permits a contact opportunity is about **0.034 kt**. This value is geometric precision on one tracing. The real ocean can differ by much more.

Here is a constructive check. Let x be the initial point, q the northeast corner of the July 15 afternoon area and p = q − x. Let v₀ be the velocity after omitting the doubtful observation. The time t = (p·p)/(p·v₀) = 318.430 h is inside the flight. A constant velocity p/t (0.2751 kt at 305.13°) reaches the corner, differing from v₀ by 0.033641 kt. Normalize this difference to get a unit vector n. All polygon vertices satisfy (vertex − x)·n ≥ 0, and every velocity in K has projection at most −0.033641 kt using the unrounded value. A smaller perturbation cannot reach the polygon. The separate projection check excludes all other windows and ship legs at that budget. The script also gives a strictly interior hit at 0.03376 kt additional speed.

The broader figures use the position margins again. Allowing up to 0.15 kt extra toward 300° leaves a small gap near 123–126 NM. With up to 0.30 kt extra, every point in the plotted 45–180 NM interval has some possible encounter. This does not imply any **one** velocity or search pattern reaches all those origins. Static points and actual buoy trajectories give different answers again.

### Addendum on the July 3 flying boat

Butter’s Wonder R66 addresses one omission. I re-read all 15 starred fixes in the [Jacobson patrol reconstruction](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/PBY.PDF) and tightened its bound. Use the same hypothetical release segment, enclosed in a disk of radius 17 NM about 2.74745°N 177.44045°W. Allow up to 2 kt drift, 20 NM sighting reach and 50 NM error at each aircraft position. Permit each time to vary by ten minutes. No heading interpolation is required.

Let a and b be earliest first and latest second fix, and r and s their WGS84 distances from the disk centre. At putative contact time t in hours since 00 GMT July 3, subtract L(t) = 17 + 20 + 50 + 2(t + 3 + 47/60) NM from each radius. The required ground speed cap is at least the larger of (r − L(t))/(t − a) and (s − L(t))/(b − t). For these data the first decreases and the second increases, so the minimum occurs at equality. Optimizing over all possible legs including omissions gives the following.

| Maximum number of omitted intermediate fixes | R66 end-of-leg bound, kt | Common contact time, kt | Minimum uniform position allowance for a 160 kt cap |
|---|---:|---:|---:|
| 0 | 227.24 | 229.13 | 136.35 NM |
| 1 | 164.66 | 167.00 | 65.19 NM |
| 2 | 140.00 | 142.67 | 0 NM |

For the last column solve the same pair of inequalities for the required common position allowance, clipped at zero. A zero bound cannot exclude an encounter. No change to the conditional nature of R47 or the [modern drift counterexamples](TRIALS.md). To reproduce, install pyproj in the environment above and run `python3 patrol.py`.

### Addendum on the merchant ship Moorby

In Wonder R72, Butter tested a diversion from [Moorby’s July 5 21:00 GMT report](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG9.PDF#page=29) to three potential times of identification by Itasca. The [typed report](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf#page=25), [deck log](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=15) and [press dispatch](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG9.PDF#page=64) motivate durations of 12.75, 13.75 and 15 hours respectively, following R72. I checked all three geometries, without deciding which time is right. Use 10 NM allowance at the diversion point, 13 NM at the identification (10 NM range plus 3 NM cutter position uncertainty) and 7 NM to see the drifting object in the original conditional experiment.

| Duration | Length-only lower bound | Minimum common speed cap | Encounter hours after start |
|---|---:|---:|---:|
| 12.75 h | 13.000 kt | 13.032 kt | 3.68 |
| 13.75 h | 12.124 kt | 12.161 kt | 3.93 |
| 15.00 h | 11.435 kt | 11.478 kt | 4.15 |

The minimum cap is **both necessary and sufficient in this model** to numerical tolerance. At 12 kt only the third chronology permits an encounter. The code returns a feasible path in each case. The witness starts the hypothetical object 143 NM along the ray, at the edge of the interval, and uses the slow current estimate. A path at this limit takes full advantage of the position margins and the ability to turn instantly. There is no established speed cap or evidence of this encounter. Other periods of Moorby’s voyage are outside the test.

For the lower bound, take any unit vectors v and w, and positive weight c. For initial and final vessel reference positions A and B, e the meeting time since diversion and T the duration, a speed cap V must satisfy

```
V (c e + T − e) ≥ c v·(q−A) + w·(q−B) − 7 |c v+w| − 10 c − 13
```

Here q is the drifting target at the meeting time. This follows from projecting the two displacements toward a common ship location and allowing the three error disks. Divide by the positive time factor. For fixed initial position and velocity the expression is linear-fractional in time so check both endpoints. For fixed time check both ends of the starting segment and the three extreme velocities. The optimizer supplies candidate normals and a feasible path. The separate lower bound holds for any such normals. Directly compute the two required speeds for the feasible path and take their maximum to get an upper bound. The program checks a gap of less than 0.001 kt. Run `python3 moorby.py` with the packages above.

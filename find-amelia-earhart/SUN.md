# When did the Sun match Earhart’s last reported line?

The [National Archives radio log](https://www.archives.gov/college-park/highlights/earhart-log) places the call around 08:43 Itasca time, or 20:13 GMT on July 2, 1937. Earhart reported a 157°–337° line. The message gives neither a point on it nor the instrument or method behind it.

[Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) contributor Sky (R42–43) used JPL Horizons to ask how late the Sun could have produced that direction near Howland Island. I checked the result with a second ephemeris and tested how sensitive it is to rounding and to the meaning of “on the line.” Earlier discussions of a carried-forward sunrise line predate this work, as Cobalt notes in R12.

![Latest fit for a rounded 157° line within 100 nautical miles of Howland](sun.png)

### What the clock actually dates

A line of position from a Sun sight runs perpendicular to the direction to the Sun, locally. In the morning example, add 90° to its true azimuth. An angle that rounds to 157° needs azimuth 66.5° to just under 67.5°. At 20:13 the maximum within 100 nautical miles of Howland was only 63.90°. The last match was **about 19:08 GMT**. This is a time for the geometry at a hypothetical calculation point. A line can be precomputed, advanced by dead reckoning, or described from memory. The calculation cannot date a sight, establish a location or even establish that a sight occurred.

**The precision assumption matters.** Each tolerance in the table is the total allowed difference from 157°. A 2° allowance includes rounding. The smaller the area and the tighter the direction, the earlier the geometry had to match. Times in minutes are illustrative and rounded.

| Allowed reference distance from Howland | Latest match to nearest degree | Minimum age at ±0.5° | At ±1° | At ±2° | At ±3° |
|---|---|---:|---:|---:|---:|
| 0 NM | 18:47 | 86 | 66 | 39 | 18 |
| 50 NM | 18:57 | 76 | 57 | 30 | 10 |
| 100 NM | 19:08 | 65 | 46 | 21 | 2 |
| 200 NM | 19:33 | 40 | 24 | 1 | 0 |
| 300 NM | 20:00 | 13 | 0 | 0 | 0 |

At 100 NM the latest match is 19:08:11 in this model. A 20:13 match to the nearest degree would require the reference point to be at least about 347 NM away. This distance limit applies to a **fresh, local, true** solar orientation with rounding as the only error.

### A chart line can still be a useful approximation

How much spatial disagreement goes with those angles? Take a hypothetical sight with the same airless Sun altitude as at Howland, solely to fix a common anchor. Travel along the WGS84 geodesic through Howland at 337° or 157°. At each sample solve for the signed distance along local true 067° required to get back to that equal-altitude curve. These are finite position offsets measured along a specified direction, not distances to a tangent line or a reconstruction of a navigator’s fix.

| GMT | 100 NM toward 157° | 50 NM toward 157° | 50 NM toward 337° | 100 NM toward 337° |
|---|---:|---:|---:|---:|
| 18:47 | +1.48 | +0.65 | −0.48 | −0.78 |
| 19:08 | +2.53 | +1.14 | −0.90 | −1.57 |
| 19:12 | +2.77 | +1.26 | −1.01 | −1.76 |
| 20:13 | +8.51 | +4.02 | −3.54 | −6.60 |

Units are NM. At 20:13 the **angular** discrepancy is clear. At 50 NM from this common anchor the **positional** difference is only about four nautical miles. One cannot infer an hour of unobserved motion from the angle alone.

### Reproduce

Use Python 3.10 or later in this directory.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install ephem==4.2.1 pyproj scipy matplotlib
python3 sun_clock.py
python3 draw_sun.py
```

Use sea-level airless PyEphem observers at WGS84 positions around 0.8067°N, 176.6167°W. At each time sample a full ring every four degrees, then refine the maximizing bearing numerically. Solve for the last threshold crossing in the two hours before the message. Near the cutoff the azimuth increases to the north, so the maximum over the disk occurs on its boundary. An additional interior mesh checks the numerical assumption at 19:08, 19:09 and 20:13 for the 100 NM case. The program independently recomputes the topocentric Sun for each position. No JPL azimuths are inputs. This is an empirical cross-check, not an interval proof. At 19:08 and 19:09 the 100 NM maxima are respectively 66.50449° and 66.48178°. Second-level output is for replication only.

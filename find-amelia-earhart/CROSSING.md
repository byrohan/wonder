# The wind forecast and a narrow edge of Itasca's search

Where might the aircraft first have crossed a hypothetical line through Howland, and which of those points did the cutter later approach? These are two separate questions. **The first crossing is not the last position.** The aircraft could have turned, continued flying, or missed that line altogether.

![Track, modeled crossings, and sensitivity to parallel line offsets](crossings.png)

### Reproduce

In this folder with Python 3.10+ and curl, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt scipy
python3 crossing.py
python3 line_search.py
python3 draw_cross.py
```

For additional sensitivity cases use `python3 crossing.py --extra`, then repeat the last two steps. Local caches are in `sources/weather` and `out`. The source of the pressure fields is [NOAA–CIRES–DOE Twentieth Century Reanalysis version 3](https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html), provided by NOAA PSL, Boulder, Colorado. The program requests NetCDF subsets and checks array digests against `winds.sha256`. See [NOAA's dataset and citation information](https://psl.noaa.gov/data/20thC_Rean/). The 3-hourly ensemble means and spreads are reconstructed meteorology, with sparse observations in this area.

### An independent calculation of the R25 crossing test

I read [Cobalt's R25 simulation](https://github.com/byrohan/wonder/blob/954ecdaaa894b52636fcafbb4c5ef47a5521de15/find-amelia-earhart-cobalt/lateral.py) and implemented its assumptions separately. No import from that repo or reuse of its output. My implementation uses NetCDF Subset Service, log-pressure interpolation between gridded fields, bilinear spatial interpolation and the velocity triangle solved for ground speed. The random generator and common draws across scenarios differ from R25.

Use the [Chater report](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ChaterReport.pdf#page=8), PDF pp.7–9, including the July 1 forecast received at Lae. It gives the first leg to Ontario with wind from ESE at 12–15, then ENE 18 to longitude 175 and **ENE 15 for the last leg**. I interpret these as knots. Another message arrived as the aircraft was leaving the ground. I test that separately. Which wind assumptions the crew used in flight is unknown.

| Scenario | R25 published median | My R25 step end | My interpolated R25 | Three forecast legs, median (5th to 95th) | NNW |
|---|---:|---:|---:|---:|---:|
| No later fix | +78 | +78.63 | +79.41 | +75.29 (−8.79 to +157.64) | 93.1% |
| Fix at 11–14 GMT | +48 | +47.55 | +48.63 | +46.01 (+2.02 to +97.12) | 95.6% |
| Fix at 16–17 GMT | +14 | +13.93 | +15.94 | +13.18 (−10.70 to +40.08) | 81.7% |
| Mid fix and wind estimate | −15 | −14.84 | −13.26 | −13.41 (−63.71 to +34.57) | 31.8% |

NM along the line, positive toward 337° true. The scenarios describe conditional simulation frequencies, not probabilities of actual flight paths.

* As in R25, place the aircraft at 04°33′S 159°07′E at 06:12 GMT. This assumes the position associated with 07:18 was already 66 minutes old. Draw one constant true airspeed from a normal distribution of mean 136 kt and SD 4. Apply one persistent wind error per component with SD 4 kt to the 20CRv3 ensemble mean. Altitude follows R25's 10,000 ft at 06:30, 8,000 at 07:18–18:30 and 1,000 at 19:12, linearly interpolated. All 20,000 draws per scenario use seed 370702.
* Steer to Howland at 00.8067°N 183.3833°E from the estimated position, compensating for the estimated wind. Maintain the last heading within 60 NM of the line in the across-line coordinate. A fix refreshes the estimate with independent 10 NM errors per axis at a uniform random time in the given interval. The wind update estimates the mean experienced so far with 4 kt errors per axis. No simulated fix or heading is an observed event.
* In the R25 check the wind used for steering changes at 165°E, then stays ENE 18. A separate case uses the Ontario station proxy 165°23′E and the same ENE 18. Compare that case with the same longitude and the drop to 15 after 175°E. This last change alone moves the median paired crossing by −2.38, −2.69, −2.99 and 0 NM respectively. The wind-update case had already switched to its own estimate. R25 records the end of the first 6-minute step crossing the line. Interpolate within that step here. Use 3-minute steps in the revised scenarios. Halving those again changes the four medians by under 0.2 NM.
* Extra cases vary the temporal coherence and amplitude of wind errors, flight level, position time and forecast. For the message arriving at takeoff I use 25 kt ESE to Ontario, then 20 kt halfway between east and ENE. With no later fix this gives +19 NM. These choices matter far more than interpolation. The spread variants scale independent standard normal errors by local component ensemble spread. They do not follow individual ensemble members. The rapid variants redraw errors every 3 GMT hours. Cases leaving the downloaded grid or not crossing by 24 GMT stay missing. One of 20,000 exits in the constant 4,000 ft late-fix stress test. In the four main cases all cross.
* Hour-of-receipt and ship-sighting filters are absent. The R25 check here concerns the crossing calculation only. Nothing about a favorable arrival time verifies the sighting, course, starting time or historical wind accuracy.

### Does the cutter approach the line?

Use the [five chart and log interpretations and visibility assumptions](README.md) from R4. Intersect the line with the union of daylight tracks buffered by 7 NM. This deliberately places stationary points at the crossing coordinates without assuming an aircraft was still there. Count each crossing once. The cutter approaches an interval from **5.2–6.9 NM SSE to 57.2–60.2 NM NNW** of the R25 island proxy. Adding darkness with the same radius barely matters here. The reference position differs from the R4 map origin by 0.4 NM, which the script accounts for.

| Static geometry, 7 NM | No update | Mid fix | Late fix | Wind update |
|---|---:|---:|---:|---:|
| Nominal crossings | 30.9–32.8% | 62.3–65.7% | 89.6–91.4% | 37.9–40.1% |
| Only trajectories crossing by 20:13 | 30.8–32.7% | 62.5–65.9% | 89.6–91.5% | 38.6–40.8% |
| Points translated 60 NM toward 337° | 6.0–6.7% | 3.5–4.4% | 13.6–18.6% | 60.6–63.8% |
| Points translated 10 NM toward 247° | 0–1.6% | 0–2.3% | 0–12.5% | 0–7.5% |
| Points translated 11 NM toward 247° | 0% | 0% | 0% | 0% |

Ranges are track-to-track variation. Translations pose separate geometric questions, without recomputing an intercept. Motion after first crossing can completely reverse which assumption gives the highest overlap.

**The last row holds for any distribution along the translated line**, including points far beyond this simulation. Project every cutter vertex relative to the island onto the unit vector toward 247°. A straight segment cannot have a larger projection than both its endpoints. Add the buffer radius. The largest result over all five tracks, including night, is 10.299 NM. It is 8.619 NM over the four log-derived tracks. This also rules out 7 NM proximity for an 11 NM initial offset and subsequent displacement with nonnegative projection toward 247° at every search instant. For comparison the script tests 1 kt west and 0.45 kt northwest from 20:13 GMT. That epoch is illustrative. The same projection bound holds at any later release if displacement always has the stated sign.

The script also checks 20,001 points along each of three parallels using direct point-to-segment distances. This resolves numerical geometry. It cannot establish the historical track within a fraction of a mile. A greater sighting radius, ship track errors, drift back across the line or a different direction change the bound. It applies only to the reconstructed early cutter route. The location of the line Earhart reported is itself unknown.

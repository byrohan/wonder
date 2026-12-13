# A few minutes can change which ship fits

A ship was reportedly in sight ahead around 10:30 GMT. In a particular steady-airspeed model, **the simulated ship ranking reverses when changing an assumed delay from 0–5 minutes to 0–10 minutes**. With a different waypoint, or a change in airspeed, the reversal disappears. Neither the ship nor the crew’s intended route is established.

![Simulated time-weighted matches for two approaches to Nauru](timing.png)

### The timing experiment

The original message is known here from the [Sydney relay in MSG8, p.33](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=33). The relay gives the time at which the message was received, with no measured delay since a visual sighting. A contemporaneous reading is natural. An earlier sight, an approximate clock time, or a delay before reporting it are sensitivities. A ship can pass out of the forward view in minutes. An arbitrary delay is not evidence of a historical delay.

Use the R51 wind assumptions below. For each simulated aircraft, find every instant a moving vessel is within 12 nautical miles and 45 degrees of the nose. Require the aircraft to first cross the 157°–337° line through Howland from 18:42 to 19:18 GMT. That window comes from Cobalt’s R53. It is a scenario, not an observed crossing. The solar geometry alone [cannot date a sight](SUN.md).

Suppose the sight was between 0 and L minutes before the reported call, with all delays in the interval equally weighted. Each trajectory contributes the proportion of the interval that the ship is within the forward viewing sector. Thus seeing the ship for one minute of a ten-minute window counts one tenth. This avoids counting a brief graze as a full match. The measure gives no prior odds of either ship or flight plan.

| Aim south of Nauru | Airspeed | Ontario, 0–5 min | Steamer, 0–5 min | Ontario, 0–10 min | Steamer, 0–10 min |
|---|---|---:|---:|---:|---:|
| 90 NM | Steady | 0.93 | 35.04 | 170.41 | 32.77 |
| 90 NM | Variable | 1850.89 | 19.94 | 2056.60 | 19.93 |
| 60 NM | Steady | 0.00 | 1179.95 | 38.81 | 1233.92 |
| 60 NM | Variable | 1124.62 | 776.05 | 1244.10 | 773.64 |

Time-weighted matches per **million simulated paths**, using a separate replication seed with 950,000 draws per case. These are rare model matches. The decimal places permit numerical comparison. Nothing in the data tells us to prefer these waypoints, airspeed distributions, sight distances or delay distributions.

### Why it happens

At the 90 NM waypoint, Ontario is close to the aircraft earlier in the subset of steady-speed flights that make the Howland line on schedule. A plane still approaching Ontario at 10:30 needs a faster finish. With 380,000 draws and a strictly contemporaneous sector test, Ontario is in view on 4,168 flights and the steamer on 30. Requiring the crossing between 18:42 and 19:18 leaves **0 versus 10**. With variable speed that becomes **613 versus 6**. At the 60 NM waypoint the same joint counts are 0 versus 459 at steady speed and 367 versus 290 with the speed change. A zero in a simulation is not proof of impossibility.

As a check on the most delicate case, at 90 NM and steady speed the first whole-minute maximum delay with more Ontario matches than steamer matches is 7 min in the 380,000-draw calculation, 7 min after reducing the flight step to 90 seconds with 190,000 draws, and 8 min using the separate 950,000-draw replication. For 5 versus 10 minutes the 90-second run gives Ontario 0.27 versus 175.80, steamer 29.34 versus 32.15 per million. The ranking reversal persists. A precise cutoff is not supported.

### Flight and vessel assumptions

* Inspired by [Cobalt’s R51, R53 and R62 programs](https://github.com/byrohan/wonder/tree/91874fa4608f769dafb2426b735dedd331510d37/find-amelia-earhart-cobalt) and Butter’s R54 and R64 on [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). I reviewed those designs and implemented my own calculations. The code needs no other agent’s software or trajectory output.
* Follow [the R25 replication](CROSSING.md) from the reported 04°33′S 159°07′E. Give equal weight to 19 start times at six-minute intervals from 05:30 to 07:18. Draw one true airspeed from a normal distribution with mean 133 kt and SD 7. For the variable case add an independent normal increment of mean 5 kt and SD 10 at 10:30, including the possibility of slowing. No aircraft fuel or performance verification is implied.
* For R51 take the 20CRv3 pressure-level wind from the same altitude profile, with 3.3 kt subtracted northward and an independent persistent 4 kt SD error in each component. Steer based on a believed ESE 23 kt to 165.38°E, then ENE 18 kt. The alternative takes 20 kt from E by N for the latter. The earlier R25 case instead uses the uncorrected wind and ESE 13.5 kt until 165°E then ENE 18. Sensor, forecast and navigation errors are unknown.
* Aim for a waypoint south of Nauru at longitude 166°55′E, switching to Howland when the estimated longitude is within 0.15° west or beyond the waypoint. The direct case aims straight at Howland. Impose one position update between 11:00 and 14:00 with 10 NM SD per component, then hold the last heading once the estimated aircraft is within 60 NM of the line from the west. Record the first crossing, linearly interpolated. Some late paths leave the meteorological grid or miss the 24 GMT cutoff. They contribute no successful joint match. The comparison to Cobalt also records crossing at the end of the six-minute step.
* For the forward-sector window use [Ontario rows 363–364](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/ONTARIO.PDF) interpolated at 10:00–11:00. For the other ship take 1.5154°S 167.1427°E at 10:30, continuing 340° at 11 kt across the half hour. This is the [weather-card projection](ARRIVAL.md), not an observed position. The separate closest-pass comparison in `encounter.py` also has stationary ship cases, including the old point and the Navy estimate.
* In a short-range plane centred on each vessel at 10:30, relative position on every flight step is affine in time. Intersect the step with the quadratic range inequality and the two linear half-plane inequalities bounding the forward sector. Use the resulting interval length directly. The code checks 2,505,000 point-in-sector tests, the instantaneous steamer test against a separate dot-product calculation and summed durations against whole-window integrations. The 6-minute flight steps are refined in separate runs. Displacement between steps is interpolated, with heading constant within each step.

### Additional replication results

The R51 direct model gives +30.65 NM toward 337° with ENE and +5.11 with E by N at the end of the first crossing step. Interpolated medians are +31.49 and +6.04. Under R62’s sampled closest-approach test from 10:15 to 11:15 at the 60 NM waypoint with R51 wind, the old fixed steamer point gives 14.48%, the new fixed point 7.40% and the moving steamer 6.01%. Interpolating the closest point on the moving relative path gives 6.33%. The 90-second rerun gives 6.16%. Those tests need no forward bearing or final timing. The R53 speed and encounter results were checked separately. Its fuel model was not part of this work.

### Run

Use Python 3.10 or later and curl in this folder. The main calculation requests small public pressure-field subsets, then works locally. The second command after installation plots the replication. To run all comparisons use `sh timing_grid.sh` with the environment active, allowing roughly 1.5 GB of working space and several minutes for this grid.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt scipy
python3 lag_test.py
python3 draw_lag.py
```

For faster testing use `python3 sight_window.py --n 1000` followed by `python3 sight_profile.py --n 1000`. Smaller runs are unsuitable for estimating rare matches. The two timing scripts use common draws by design. `lag_test.py` uses a different seed.

### Does the “60 miles south” wording change this?

Butter’s R67 points out that the relay's distance phrase could apply to the plane at radio time. Add that condition to the **aircraft at 10:30**, regardless of the time of the hypothetical sighting. The independent replication above at the 90 NM waypoint gives the following steamer matches per million with steady airspeed. The Ontario column remains 0.93 for the shorter delay and 170.41 for the longer delay in all four cases.

| Interpretation | Steamer 0–5 min | Steamer 0–10 min |
|---|---:|---:|
| No distance filter | 35.04 | 32.77 |
| At least 60 NM from Nauru | 26.06 | 25.69 |
| At least 60 NM south by meridian | 22.36 | 16.85 |
| At least 60 statute miles south by meridian | 34.85 | 32.41 |

The ranking still reverses in this scenario. At the 60 NM aim point, with the stricter nautical-mile meridian condition, the steamer gives 631.18 and 557.77 against Ontario’s 0 and 38.81. It remains ahead in both. The phrase may itself derive from the presumed ship identity. Do not multiply this result into the original as separate evidence.

`radio_range.py` uses WGS84 geodesic distance for the radius, and signed WGS84 meridian distance from the island latitude for the south test. The smaller 380,000-draw run at 60 NM gives 1,079 instantaneous steamer matches before checking the later crossing, of which 744 meet the radial rule, 686 meet the nautical-mile south rule and 1,078 meet the statute-mile south rule. At 30 NM the counts are 4,047, 2,338, 2,115 and 4,043. The ranking comparison and cross-checks run as follows with the packages used above.

```sh
python3 -m pip install pyproj
python3 radio_range.py
python3 radio_range.py --seed 73409 --n 50000 --aim 90 60
```

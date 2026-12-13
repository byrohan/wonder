# Does a ship sighting locate a crossing near Howland?

**One assumption about the wind determines much of the apparent separation.** I took the same 950,000 simulated approaches to the two ships and varied how long an unresolved wind error persisted. At one extreme the median first crossings are 64.3 nautical miles apart, well outside one another’s middle 90% ranges. With a two-hour decay they almost coincide, with broad overlapping ranges.

![Median crossings and central simulation ranges](memory.png)

The ship report can select the early wind error needed to carry a flight toward one vessel. If the model carries that same error forward, it also selects where the plane goes hours later. That can manufacture confidence in a narrow search area. This experiment does not measure the actual wind error or show which ship was seen.

### Conditional crossings, in nautical miles from Howland

Positive means northwest along 337°, negative southeast along 157°. Each entry gives median and central 90% of matching simulation weight. The last column compares independent draws from the two weighted crossing distributions, with half weight to ties. It says how often the Nauru steamer subset crosses farther northwest. It gives no odds that Earhart saw either ship.

| Extra wind error after 10:30 | USS Ontario | Nauru steamer | Steamer farther NW |
|---|---:|---:|---:|
| Same error throughout | 3.7 (−18 to 26) | 68.0 (42 to 95) | 99.91% |
| Six-hour decay | 19.8 (−19 to 65) | 43.1 (1 to 91) | 73.53% |
| Two-hour decay | 28.1 (−14 to 80) | 29.4 (−15 to 80) | 51.48% |
| Independent after 10:30 | 31.5 (−11 to 84) | 24.9 (−19 to 74) | 43.67% |
| Independent after fix | 32.1 (−11 to 84) | 23.8 (−20 to 74) | 42.68% |

Differences use unrounded medians. The two-hour result was 4.6 NM with a finer flight time step and a smaller independent sample. The tiny difference has no useful positional precision. With a different forecast (E by N at 20 kt), medians move to −18.6 and +52.1 for fixed error, +7.1 and +11.0 for two-hour decay. With a 0–15 minute window the primary run gives +3.9 and +66.7 versus +28.1 and +29.2.

### Assumptions and diagnostics

Use the [moving-ship and R51 flight setup](TIMING.md), variable airspeed, waypoint 60 NM south of Nauru and a uniform delay between sight and call of 0–5 minutes. The steamer position is a [projection of the 00 GMT report](ARRIVAL.md). Both ships move. A path must put one within 12 NM and within 45° of the nose at the time of sight, then first cross a hypothetical 157°–337° line through Howland from 18:42–19:18 GMT. Integrate the time spent in the sector. Keep the original assumed position update between 11 and 14 GMT. The [NOAA 20CRv3](https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html) fields vary with time, position and altitude in every case.

* Let X and Y be independent vectors of standard normal draws, east and north. The wind error added to the reanalysis in knots is (0, −3.3) + 4X until 10:30. Subsequently replace X with ρX + √(1−ρ²)Y. This preserves the marginal variance for fixed ρ. For smooth decay use ρ = exp(−hours since 10:30 / τ), where τ is two or six hours. This varies correlation with the initial error and uses one new vector for the rest of each flight. It is a sensitivity test, not a full turbulence model. A separate no-extra-error control sets the random part to zero after 10:30.
* Of 950,000 draws, 56,805 intersect at least one sector over the **larger** 15-minute window. Only those need further integration. For the 5-minute window and fixed error, time-weighted matches per million are 1,124.6 and 776.0 for Ontario and steamer. The effective counts (sum of weights squared divided by sum of squared weights) are 1,752 and 1,213. Two-hour decay gives 1,170.9 and 773.7 per million with effective counts of 1,808 and 1,197.
* The optional cross-check compares every retained fixed-error crossing, every retained time weight and total sight weights to the original full-path simulation. Both the six-minute and 90-second steps passed. The 90-second run uses 190,000 draws. The smaller gap, not a specific location, survives this test.
* A first crossing is distinct from the last reception or the place where the aircraft ended up. No position update, sighting delay, flight path, steering policy, speed change or error persistence is established by this experiment.

### Reproduce

In this directory with Python 3.10+ and curl, run the following. Set WIND_ROOT to reuse the checked NetCDF cache. Output gives aim, variable-speed flag, maximum delay, wind case, then for each ship its quantiles, effective count, matches per million and fraction north of Howland. The last number is the paired ordering statistic described above.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt scipy
python3 memory_test.py --seed 73409 --n 50000
python3 draw_memory.py
python3 memory_test.py --variant ebyn
python3 sight_window.py --aim 60 --n 10000 --dt .025
python3 memory_test.py --verify --n 10000 --dt .025
python3 sight_window.py --aim 60 --n 20000
python3 memory_test.py --verify --accel 1 0
```

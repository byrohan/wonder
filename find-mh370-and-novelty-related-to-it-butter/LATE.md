# Does the shell imply a hard 70°E limit?

**I cannot recover such a limit.** In this experiment the temperature record does move the simulated starting positions west. Even so, **808 of 967** of the closest fits start east of 70°E. This only concerns the assumed day of attachment of one barnacle, almost a year after the loss of the aircraft.

This is a stress test of a geographic interpretation prompted by [the movie and score tables](MOVIE.md). It is a separate forward experiment, with different spread, launch distribution, transport and temperature scoring. It cannot tell us what the original authors would get with corrected input files.

## Starting in February instead of on the seventh arc

Release points on 25 February 2015. Keep complete temperature sequences that finish within 200 km of the northeast Réunion reference on 29 July 2015. Among those, rank by root mean square difference from the 49 dated shell temperatures and take the best 5% in each transport case.

| Leeway left of downwind | Median longitude | Middle 80% of longitudes | Median latitude | Starts east of 70°E |
|---|---:|---:|---:|---:|
| 10° | 74.6°E | 68.0–84.5°E | 27.5°S | 263/306 |
| 15° | 76.2°E | 68.5–87.5°E | 26.1°S | 282/334 |
| 20° | 74.9°E | 67.9–89.0°E | 26.3°S | 263/327 |

* Before temperature ranking, 18,383/19,303 arrivals are east of 70°E. The thermal fit shifts the share from 95.2% to 83.6%. The starting distribution, ocean transport and endpoint requirement all matter. The best fits still represent the early drop poorly. Only four of those 967 cool by at least 3 °C over the first 15 days.
* At endpoint radii 100 and 300 km, the east counts are 91/111 and 2,211/2,892. At 200 km with a free constant temperature offset, 777/967. With only the early sample days, 710/967. These are not independent samples.
* At 15°, changing the assumed age from 115 through 154 to 193 elapsed days moves median starting longitude from 72.4° through 76.2° to 82.9°E. With the downwind-only control at 154 days it is **67.2°E**. The temperature data cannot choose among these motion and age combinations here.
* The 5% RMS error cutoff is lower in the wrong final year 2013 than in 2015 for the same three main drift angles, consistent with the [full-length check](FLEET.md).

## Design

Each of 5,408 half-degree cells from 48–100°E, 40–14°S gets 256 launches with uniform longitude and sine of latitude within the cell. Equal sampling per cell gives more draws per square kilometre in the south. The limited launch box and the lack of any prior transport screen prevent an inference about where the flight ended. These sensitivities are frequencies in a design, not location probabilities.

Run the [FLEET.md](FLEET.md) dynamics, with the starting day and initial random motion reset at the start of each tested growth period. Interpolate model temperatures to the archived knot days after linearly rescaling the times. Use all 11 models in 2015 and the three main models in 2013, 2014 and 2017. Each has three ages, giving 60 batches and 83,066,880 launches, sharing initial draws across scenarios. Compare 100, 200 and 300 km endpoint radii, and 1%, 5% and 10% cutoffs. Time alignment and temperature extraction are tested on saved daily positions. See [all scenario counts](results/late_coverage.csv) and [all fits](results/late_fit.csv). Source credits and implementation limitations in FLEET.md also apply.

Run these after the [README](README.md) setup. The initial command acquires ocean subsets and reuses cached inputs when present.

```sh
.venv/bin/python late.py prepare full
.venv/bin/python fingerprints.py
```

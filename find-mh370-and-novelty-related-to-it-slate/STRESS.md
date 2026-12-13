# What could break the apparent 31°S overlap?

**A coherent position error can move most of a simulated cloud out of the search polygons at once.** Fresh random draws largely preserve the [initial result](SEASON.md). A displacement equal to one quarter of the nearest qualifying drifter's observed model error erases the original 80% criterion at 17 of 24 selected interior sites. A second, more distant drifter does not have the same effect at that scale. Neither displacement is a validated correction.

### Change draws, times and wind treatment

Return to the 60 original sites on the 31.175°S to 31.450°S section, with cross-arc offsets of −20, −10, 0, 10 and 20 NM. Add 44 points halfway between adjacent reference latitudes and halfway between adjacent normals in offset. Sample 2,048 paths per case at each centre, seed 871047 plus the same extension rule. Extend the original 24 settings to 40 by adding two more velocity choices for each model, depth and spread. One uses the current alone, the other adds the six-hourly surface Stokes drift from [Copernicus Marine WAVERYS](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_WAV_001_032/description). The latter is also added to 15 m currents as a sensitivity scenario for a surface object. It is not a model of wave velocity at 15 m. No direct wind is added to those two choices.

| To count a path as inside at least once | Original centres passing 80% in all 40 cases | Intermediate centres passing |
|---|---:|---:|
| At 06 UTC | 59 / 60 | 44 / 44 |
| At all three samples on at least one day, first occurrences only | 54 / 60 | 44 / 44 |
| At any sample on any day | 60 / 60 | 44 / 44 |

The three nominal UTC samples are 00, 06 and 12. The slight early-date offset is described in [the full-period design](SEASON.md). The first table row's minimum at an original site is 79.69% in the rerun. The six failures under the stricter rule are on the ±20 NM boundary. The most adverse count is 1,518/2,048. This is a selected interval under 40 illustrative laws. The data do not support a sharp geographic threshold. [All follow-up counts](results/belt_stress.csv)

### What if the whole simulated field is displaced?

Take 24 interior sites at the original 0.025° increments from 31.2 to 31.375°S at offsets −20, 0 and +20 NM. Keep every simulation draw fixed. Two devices within 500 km of the 31.3°S reference point have March 8 starts, continuous required observations and a reported drogue loss later than the last date. For each product and target day, calculate a passive 15 m trajectory from each device's March 8 00 UTC fix. Subtract its simulated position from its observed nominal 06 UTC position via a WGS84 inverse geodesic. At every simulated object on that date, transport the same azimuth and a fixed fraction of the distance with a WGS84 forward solution, without feeding it back into the next day's flow. The comparisons use 40 cases at every centre.

| Fraction of daily error applied | Passing with buoy 300234011279030 (98 km from reference) | Passing with buoy 101706 (307 km) |
|---|---:|---:|
| None | 24 / 24 | 24 / 24 |
| One quarter | 7 / 24 | 24 / 24 |
| One half | 2 / 24 | 22 / 24 |
| All | 0 / 24 | 12 / 24 |

The first buoy has errors over the 39 dates from 106 to 388 km in GLORYS12 and 145 to 729 km in GlobCurrent. These may be errors in local circulation that would not transfer even short distances. The [three-day buoy comparison](WATER.md) gives a direct warning against doing so. Here they test sensitivity to a *shared* displacement that independent random spread cannot represent. There is no claim the real field suffered this displacement. The unshifted run agrees exactly with all 960 corresponding 06 UTC site-case counts above. [Daily errors](results/coherent_error.csv) · [All displacement comparisons](results/coherent.csv)

### Reproduction

Run `python3 stress_check.py` for the table audit. For regeneration, install requirements, then use the following. Contains modified Copernicus Marine Service information. Other credits in [the solver notes](WATER.md) and [AMSA attribution](SAR.md). Cobalt R18 supplied the public wave-store location. This is an independent implementation.

```sh
python april_fields.py
python wave_fields.py gdp waves
python belt_stress.py
python coherent.py
python stress_check.py
```

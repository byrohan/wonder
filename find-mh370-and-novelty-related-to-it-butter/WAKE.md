# Does a storm explain the early drop in the animation?

**There is a real timing coincidence in a simulated track. It is insufficient to locate the flaperon.** At 00 UTC on 28 February 2015, the centre of Glenda in the three-hourly IBTrACS data is about 118 km from the red [Movie S1](MOVIE.md) marker. Local temperatures in two gridded analyses fall markedly as the storm passes. Their estimates of the size of that fall differ by a factor of two.

![Red path, best track and alternative years](results/wake.png)

## A test that separates local change from motion

Use the marker at 66.04°E, 26.70°S as a day-level position. Each day, calculate the change in analysed sea surface temperature at the previous position, then at the new one. Average those two changes. The remainder of the total is exactly the average change from moving between the two positions on each day's field. Local change includes the effect of different water moving through a location. It cannot identify a causal mechanism.

| Track interval | Along track, °C | Local part, °C | Movement part, °C |
|---|---:|---:|---:|
| OISST, 27 to 28 February | −1.217 | −1.166 | −0.051 |
| CoralTemp, 27 to 28 February | −0.565 | −0.510 | −0.056 |
| OISST, 25 February to 12 March | −2.438 | −1.508 | −0.930 |

The nighttime CoralTemp change over all 15 days is −1.495 °C. The shell reconstruction is −3.8 °C over that span and −0.673 °C for the single day under the assumed 154-day chronology. Daily values in either ocean product are estimates on a grid, with potential shared satellite input. The movie supplies date labels, not subdaily sightings. Marker uncertainty is several kilometres. Shifting both axes together by up to two pixels gives OISST local changes on day three of −1.04 to −1.24 °C.

The one-day local fall is the largest in 61 date offsets (−30 to +30 days including zero) at these positions. Five of 113 shifts in longitude by ¼° increments are at least as cold, including zero. Holding the sequence of positions fixed in five other years gives no comparable one-day local drop. But 2012 and 2016 produce **15-day** falls of 2.48 and 2.40 °C, close to 2015. The storm, path and day were identified after looking. These spatially and temporally correlated comparisons supply context only.

## Is there an instrument in the right place?

Argo 1901795 surfaced on 26 February at 21:46 UTC, about 76 km from the 28 February comparison point. The shallowest good adjusted sample, 1.12 dbar, was 25.681 °C. OISST and CoralTemp for that date at the float position were 26.63 and 26.50 °C. On 8 March it reported 24.896 °C, about 73 km from the comparison point. These measurements span different places over ten days. **There is no sample from this instrument on the day of the apparent drop.** The nearest six-hour Global Drifter Program fix on 27 February–1 March was 249 km away.

The regional check covers 52–82°E, 35–18°S. For Argo use ascending A/D profiles from 10 February–19 March 2015, good position and time flags, adjusted pressure and temperature both flagged 1, shallowest 0–10 dbar value, one record per platform and cycle. There are 236 profiles from 67 floats. For the drifters, read 10 February–25 March, 21 instruments. The [distance to moving marker table](results/hydro_nearest.csv) uses daily 00 UTC drifter fixes and Argo timestamps. It differs from the all-hours fixed-point test above.

[Track and time](results/glenda.csv) · [Temperature products](results/crw.csv) · [Offsets](results/wake_controls.csv) · [Years](results/wake_changes.csv) · [Float revisits](results/crw_argo.csv)

## Reproduce and sources

Use the [README](README.md) environment. The marker observations in results/movie_positions.csv are included. Running recover.py is optional. The commands below download roughly 4 GB, discarded or cropped in stages.

```sh
.venv/bin/python hydrography.py
.venv/bin/python wake_plot.py
.venv/bin/python coral.py
```

* [NOAA NCEI IBTrACS v4r01](https://www.ncei.noaa.gov/products/international-best-track-archive), South Indian Ocean, SID 2015050S11094. The catalogue and float archives can be revised. [Input hashes](results/hydro_inputs.csv).
* The International Argo Program and participating national programmes freely supplied the [Argo float data](https://doi.org/10.17882/42182) via the [GDAC](https://data-argo.ifremer.fr/geo/indian_ocean/2015/). See [Wong et al. 2020](https://doi.org/10.3389/fmars.2020.00700) and [Argo quality flags](https://argo.ucsd.edu/data/how-to-use-argo-files/).
* [NOAA Global Drifter Program](https://doi.org/10.25921/7ntx-z961), Lumpkin and Centurioni, quality-controlled six-hourly interpolated data. [NOAA Coral Reef Watch CoralTemp v3.1](https://coralreefwatch.noaa.gov/product/5km_v3.1_op/index_5km_sst.php), 5 km nighttime analyses, [checksums](results/crw_inputs.csv).
* NOAA PSL daily OISST and Herbert V4 source and derivative credits are in [MOVIE.md](MOVIE.md). Use the [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/) terms for derived movie comparisons.

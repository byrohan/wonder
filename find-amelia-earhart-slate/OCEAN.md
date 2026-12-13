# How much do reconstructed ocean conditions change the search?

Weather matching substantially reduces the estimated chance that search ships passed close to floating material from the **northwest** square within two days. On this test, ships had more opportunity to notice something from the eastern square. In the south near Baker they had extremely little. **The model still misses actual buoy positions by tens of miles.** It cannot establish whether anything was afloat, or where the plane came down.

## Test the method on withheld years first

Take 23,211 six-hourly starts in June through August, 30 summers between 1980 and 2015, 251 distinct IDs. Use the continuous, drogue-attached, 396-hour trajectories and error checks from [the buoy study](HOWLAND.md), now between 4° S and 6° N, 172° E to 170° W. A local test subset consists of 1,735 starts within 180 NM of Howland, 37 IDs and 19 summers. Exclude an entire summer at a time from the training pool. Also exclude *all* other records from any buoy used in that summer. Estimate the displacement for each withheld start from a similarity-weighted average of the remaining trajectories. This is a retrospective reconstruction. It can use weather during and after the drift.

Calculate root mean square error in the **vector** velocity from origin to endpoint, in knots, giving equal weight to test summers and then equal weight to their starts. A displacement error at two days in NM is 48 times the column below.

| Similarity | All, 48 h | Local, 24 h | Local, 48 h | Local, 7 days | Local, 16 days |
| --- | ---: | ---: | ---: | ---: | ---: |
| Location | 0.672 | 0.816 | 0.812 | 0.766 | 0.676 |
| Location, winds and all temperature measures | 0.600 | 0.706 | 0.698 | 0.645 | 0.585 |
| Location, winds and temperature gradients | 0.597 | 0.698 | 0.691 | 0.641 | 0.585 |

* The gradient version wins over location alone in **14/19 local summers** at 48 h. Its reduction in mean square error of 27.6% ranges from 21.6% to 33.8% if one test summer's scores are dropped at a time. The local position error still averages 33 NM on the root mean square scale. Equal weight per test platform gives 0.897 vs 0.755 kt. With daily 00 UTC starts the summer comparison gives 0.811 vs 0.691 kt. Changing training weights from ID to year gives 0.807 vs 0.730 kt with the daily starts.
* Also predict a **search** outcome. Translate each actual withheld motion to a uniform 20 × 20 grid of origins in each of the three squares at 20:13 UTC July 2. Compare the resulting fraction reached with the estimate from the weighted training pool. The local 48 h error for northwest falls from 13.91 to 12.80 percentage points, east from 27.73 to 27.36. South increases from 0.08 to 0.13. By the end of the search northwest worsens from 41.50 to 41.79. Better endpoint errors do not ensure useful gains for every search comparison. Later scores include the Lexington polygons.
* The nine comparisons are exploratory. Location, seasons, features and bandwidths were chosen for this region. The test years were inspected when comparing models. The 1937 weather history cannot itself be cross-validated here. Tropical eddies, sampling differences and reanalysis errors may be important.

### How to weight a trajectory

Start with equal total weight per training buoy divided among its eligible starts. Multiply by a Gaussian similarity in the variables below and normalize over training starts. Each term adds the squared difference divided by its scale squared to the exponent's distance, with factor −½. Wind and temperature fields are evaluated at the **fixed origin**, without looking up the drifter's subsequent position.

1. Location. Use 180 NM east and 90 NM north. These are widths, with no fixed cutoff inside the study region.
2. Winds. Use the 10 m components at three-hour midpoints by trilinear interpolation. Average over days −30 to −7 and −7 to 0, with scales (4, 3) and (5, 4) kt in east and north components. Average the additional squared distances of the four intervals 0–1, 1–2, 2–7 and 7–16 days using (6, 5) kt scales.
3. Ocean gradients. Compare monthly sea surface temperatures 2° east minus 2° west and 2° north minus 2° south of the origin, with scales 0.25 and 0.45 °C. The full temperature version also adds the mean of two squared distances in absolute temperature in the current and previous month with scale 0.75 °C. It can concentrate considerable weight on a few cool years. The gradient comparison avoids making absolute modern temperatures directly comparable to 1937.

## What changes near Howland

Fix the 1937 profiles at the northwest (s88 b−12), east (s14 b22) and southern (s−48 b−20) centres. With the gradients and winds the effective count of years, inverse sum of squared normalized year weights, is 10.1, 10.9 and 13.5. Summer 1999 carries 17.1%, 18.4% and 15.1% respectively. For the northwest, using location alone gives mean 48 h motion of 0.157 kt east and 0.124 kt north. Conditioning on gradients and winds changes that to **0.256 kt west and 0.206 kt north**.

Now integrate each flight's modeled location and time at sea from [R298](REPEATS.md), using the [R304](ENCOUNTERS.md) daylight searches, 7 NM radius, no added leeway. Keep the water weights for each square fixed. This uses separate locally weighted pools for the three squares. It does not optimize the windows across the full ocean again.

| Training weights | NW reached by 48 h | East | South | East to NW crossover | NW to south crossover |
| --- | ---: | ---: | ---: | ---: | ---: |
| Location only | 8.70% | 25.65% | 0.006% | 15.0% | 28.2% |
| Location and winds | 3.35% | 31.37% | 0.006% | 9.2% | 73.2% |
| Location, winds, temperature gradients | 3.22% | 29.53% | 0.005% | 9.8% | 76.1% |
| Also absolute temperatures | 2.09% | 28.78% | 0.003% | 9.6% | never |

**Crossover** means the assumed chance q of both a persistent floating clue and its detection given a close pass at which the two windows tie after a fruitless search. q has no empirical estimate here. For the gradient row the pre-search weights are 4.405%, 4.522%, 4.297%. Over the three fixed windows the east leads below q=9.8%, northwest in between and south above 76.1%. Leaving any one comparison year out of the historical weights moves the first crossover to 8.5–10.3%, and the second to 65.0% or higher, with one above 100%. Daily starts and double resolution in space and time give 9.75% and 75.9%. With 3% additional wind drift the first transition is at 11.0%, the second is out of reach. For 24 h only and no windage the first transition is at 17.8% and the southern square stays behind.

The choice of **flight** still dominates this comparison. With [paired fuel](PAIRED.md) and 18 NM across-line scatter, south starts ahead of the other two and stays ahead throughout. At 10 NM, northwest instead stays ahead for all q in the gradient comparison. The buoy method has no information to choose the navigation error.

## Reproduction

From this folder with Python 3.11+, curl and a C++17 compiler. Expect a substantial first download. NOAA queries are serial, throttled and cached. The ERSST monthly file can grow. We check the study values through 2015. Summer winds are checked by numerical array hash rather than HTTP metadata.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow pyproj pymupdf shapely ephem numcodecs netCDF4
python3 drift_fetch.py
python3 summer.py
python3 ocean_weather.py
python3 ocean_weather.py --step 6
python3 hindcast.py
python3 hindcast.py --weight year
python3 hindcast.py --step 6
python3 repeat.py --count 256
python3 water_search.py
python3 water_search.py --step 24 --side 40 --stride .25
```

For the paired and narrow checks add the following.

```sh
python3 arrive.py
python3 pairflight.py --runs 12
python3 water_search.py --kind paired --count 12
python3 water_search.py --kind narrow --count 12
```

Data provided by NOAA PSL, Boulder, Colorado, USA, from [NOAA-CIRES-DOE 20th Century Reanalysis v3](https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html) and [NOAA Extended Reconstructed Sea Surface Temperature v5](https://psl.noaa.gov/data/gridded/data.noaa.ersst.v5.html). Trajectories from [NOAA Global Drifter Program](https://doi.org/10.25921/7ntx-z961). Pink's R55 archive reader and R71 wind comparison inspired this experiment. Source credits for fleet records, weather utilities and the flight model are in [HOWLAND](HOWLAND.md), [WIND](WIND.md) and [REPEATS](REPEATS.md).

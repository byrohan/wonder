# The wind at a station and the wind along a flight

**A discrepancy can persist at one location and disappear along an aircraft's route.** This matters because a constant wind error in a simulation makes the reported ship unusually predictive of a crossing near Howland. In these experiments the median difference between ship scenarios drops from about 50 nautical miles to under five when the wind comparison travels with the plane. Its sign even changes across years.

![Median crossing differences with moving and stationary wind comparisons](transfer.png)

## Weather comparison

Compare the northward wind component in two reconstructions, [NCEP/NCAR Reanalysis 1](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html) minus [Twentieth Century Reanalysis V2](https://psl.noaa.gov/data/gridded/data.20thC_ReanV2.html). Data provided by NOAA PSL, Boulder, Colorado. Their disagreement is an observable substitute for a missing quantity. The actual 1937 wind error is unknown. V2 is a separate version of the 20CR product from the [V3 baseline](https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html) used to fly the plane. The V3 summer pressure requests timed out. V3 was available for the flight itself.

Take June–August 1950, 1980 and 2010 to span three observation eras. Work at 850 and 700 hPa, two standard levels bracketing much of cruise. These choices are exploratory. For each of 92 dates per year, make two paths passing through the reported early position at 06 GMT, one candidate ship at 10:30, and Howland at 19. Interpolate linearly in latitude and longitude. For the control, stay at the steamer’s projected 10:30 position. The control changes only where we sample the discrepancy. The simulated aircraft always flies.

For each path and level, compare the daily mean discrepancy from 06–10:30 with that from 13–19. The means use a 15-minute grid and trapezoidal integration of the interpolated six-hourly fields. Pearson correlations across days follow.

| Year | hPa | Fixed | Via Ontario | Via steamer |
|---|---:|---:|---:|---:|
| 1950 | 850 | .853 | −.123 | −.104 |
| 1950 | 700 | .841 | −.124 | −.089 |
| 1980 | 850 | .836 | −.202 | −.242 |
| 1980 | 700 | .822 | −.268 | −.297 |
| 2010 | 850 | .756 | .280 | .266 |
| 2010 | 700 | .783 | −.018 | −.007 |

Every stationary correlation exceeds both moving ones. The smallest difference is .476 in 2010. In each case the middle 95% of 5,000 circular moving-block resamples of the difference stays above zero with either 7- or 14-day blocks. These are dependent comparisons of the same weather. The 12 comparisons provide no independent counts of historical odds. The script also prints direct 06 vs 18 comparisons without time interpolation.

On July 2 itself, in an additional check using the [flight altitude schedule](TIMING.md), the northward difference between V2 and V3 on the steamer path goes from −2.31 kt at 10:30 to +0.77 kt at 18. Its early and late means are −1.21 and −0.60 kt. The products share many inputs and one day cannot estimate a correlation.

## Replaying the flights

Keep the [R82 variable-speed setup](MEMORY.md), including the 60 NM waypoint, 0–5 minute reporting delay, 12 NM sector within 45° of the nose and first line crossing from 18:42 to 19:18 GMT. With 380,000 flight draws, a fully persistent random error gives a 62.87 NM steamer-minus-Ontario gap. The difference from the larger R82 sample reflects Monte Carlo variation.

For each comparison separately, standardize the across-day early discrepancy and every later time step to mean zero and variance one. Regress the later series on the early mean, retaining one residual time series per day. After 10:30 take the regression slope times the flight's original normalized northward error plus the residual series from one uniformly sampled day. Use the same day for every late step of that flight. This preserves the fitted later covariance before selecting sightings, which the code checks algebraically. Scale to 4 kt and retain the −3.3 kt adjustment. The eastward error persists throughout in the main run. The post-call wind can change abruptly. The proxy cannot distinguish model biases from true atmospheric variation.

Use each template for **both** ship hypotheses. Reuse the random draws and the daily indices. Positive positions mean nautical miles along 337° from Howland. Pooling gives each template the same number of initial flights, then applies sight-duration and crossing weights. The templates reuse flights and are neither independent draws nor calibrated prior probabilities.

| Discrepancy sampled | Ontario median | Steamer median | Signed gap | Steamer farther NW in weighted comparisons |
|---|---:|---:|---:|---:|
| At one point | +9.8 | +60.1 | +50.4 | 96.1% |
| Along either route | +31.6 | +27.0 | −4.6 | 44.7% |
| Along either route, redraw eastward error | +31.8 | +26.1 | −5.7 | 43.0% |
| Along either route, E by N forecast | +8.6 | +5.0 | −3.6 | 45.9% |

Gaps use unrounded medians. The moving comparison spans **−14.17 to +14.12 NM** across individual templates, the fixed one +46.78 to +52.58 NM. A different flight seed yields pooled gaps of −3.15 and +50.92 NM respectively. A 15-minute reporting window gives −4.56 and +48.67 NM.

The two main moving distributions overlap heavily. Their middle 90% intervals are −5 to +69 NM and −10 to +67 NM. Under the E by N forecast these shift to −28 to +43 NM and −31 to +43 NM. A different route, pressure level, error model or position update could shift them again. The historical identity of the sighted ship remains unresolved. The first crossing is not an estimate of where the plane stopped.

## Reproduce

Python 3.10+, curl, and the packages below suffice. The program downloads small NetCDF subsets, delays between requests and verifies the decoded arrays. Set WIND_ROOT and PAIR_ROOT to reuse caches. The three main commands after installation reproduce the table and figure. Additional commands test the forecast and independent random seed.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt scipy
mkdir -p out/memory
python3 wind_compare.py
python3 wind_replay.py --station > out/memory/station.log
python3 wind_replay.py --both --east > out/memory/combined.log
python3 draw_transfer.py
python3 wind_replay.py --both --variant ebyn
python3 wind_replay.py --station --seed 82713
python3 wind_replay.py --both --seed 82713
```

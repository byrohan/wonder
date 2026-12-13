# If the search ended at the last call

How far away could the plane have ended up **without** more reversals? A decision to leave the area at 20:13 GMT changes the answer far more than a few miles of uncertainty in the line. A course continuing southeast for the modeled remaining fuel puts the leading square roughly 180 NM away. An 8% change in fuel flow moves that peak by well over 100 NM in either direction.

This comparison follows the [July 7 consultation](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG9.PDF#page=81) and the [July 12 relay of a comment from Noonan's wife](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG10.PDF#page=48) about turning back when uncertain. The [Navy review](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf#page=55) discusses assumptions. These documents do not establish that a diversion happened. The comparison extends Wonder R95's reachability question with the flight-specific wind, time, position estimate and remaining fuel at the last call.

## What if the crew flew a final course?

Use the basic [no-hold](CIRCLES.md) control, no extra predawn fix, empirical sight errors, nominal paired consumption. At 20:13 complete a 20° banked turn from the simulated heading toward a chosen ground course, correcting for the forecast wind. Continue on that air heading until modeled exhaustion. The two western choices are different approximations to a return course. Weight for radio silence and the published search area and remove flights passing within 10 NM of **any** listed island point during the additional leg. This cull is a deliberate stress test for a sea ending. It neither identifies all land nor models whether anyone would see it.

| Assumed plan | Best 20 NM square, s and b | Latitude and longitude | Share | Mean radius | Beyond 200 NM |
| --- | ---: | --- | ---: | ---: | ---: |
| 157° | −178, −26 | 2.093° S 175.856° W | 3.535% | 178 NM | 39.1% |
| 337° | 186, −22 | 3.517° N 178.165° W | 3.075% | 209 NM | 52.0% |
| 270° | 106, −166 | 1.352° N 179.854° W | 1.520% | 230 NM | 60.0% |
| 258° | 78, −174 | 0.870° N 179.794° W | 1.461% | 229 NM | 59.3% |
| Aim at Gardner | −178, −34 | 2.146° S 175.979° W | 3.477% | 181 NM | 40.0% |
| Aim at Nikunau | 50, −178 | 0.415° N 179.673° W | 1.800% | 225 NM | 57.7% |

Under 157°, raising burn by 8% moves the peak to (−50, −26) near southwest Baker and raises its share to 6.91%. Lowering burn by 8% moves it to (−338, −30), 2.45%. Reserving 15 minutes at nominal burn gives (−130, −26), 3.92%. These shares have separate denominators for each plan. A higher peak under one plan cannot tell us whether that plan was chosen. The low-burn calculation right-censors at 259 minutes after the final call.

## Is a reachable island easy to find?

A target picked from the navigator's **estimated** position and forecast winds can be missed even with enough fuel. For a comparison, also steer using the simulated actual position and local wind, updating every three minutes. Tabulate the fraction passing within 10 NM of the intended reference point. This ideal steering gives an illustrative comparison, with time still spent turning. It is not a mathematical upper bound over every possible route. No attempt is made to predict landing or survival.

| Target | Estimate at last call | Ideal updates | Estimate plus silence weights | Ideal plus silence weights |
| --- | ---: | ---: | ---: | ---: |
| Nikunau | 1.44% | 8.31% | 0.20% | 1.18% |
| Arorae | 1.17% | 6.62% | 0.14% | 0.83% |
| Gardner | 4.54% | 15.12% | 0.83% | 3.10% |
| McKean | 7.87% | 27.91% | 2.02% | 8.23% |

The first pair uses only the entry screens through 20:13. The second applies the earlier silence weights to the fuel time. Neither applies the post-call island cull or illustrated map. The gap between approaches persists under lower burn. For example, without silence the Nikunau comparison becomes 13.5% vs 87.1%. Carrying missed-call probabilities unchanged on a long diversion is a strong assumption.

## Reproduce

Use the [NIGHT](NIGHT.md) environment. The output [diversion.csv](diversion.csv) contains 576 rows with either the control or Achernar and Venus, with and without a hold to 19:30, four energy choices and 14 direction or target choices. For the deliberately ideal paths only the intended target's encounter distance is meaningful. Blank fields indicate maps that were not computed. Reference locations follow R95. Use a 4 NM mesh on a 1,600 NM square with the original local chart projection. Earth curvature and changing magnetic variation are additional sources of error over long distances.

Extend NOAA 20CRv3 winds at 975 and 1,000 hPa to 164–202° E, 16° S–18° N and through 03 GMT on July 3. No tests required clipping this extended grid. The wind discrepancy is still carried forward from dawn, particularly questionable on the longer legs. The quarter-turn tests check speed, radius and elapsed time. Halving the integration steps over 871 sampled arrivals changed no 10 or 20 NM encounter classification for the five ideal targets in the test.

```sh
python3 offshore.py
python3 check_dispatch.py
python3 dispatch.py --count 12
python3 dispatch_report.py --count 12 --csv sources/night/full-diversions.csv
```

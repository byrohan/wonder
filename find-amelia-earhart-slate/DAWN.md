# If a Sun sight set the turn, how much would its accuracy matter?

A particular 1935 trial gives a scale for **testing** navigator error. It does not tell us what Fred Noonan saw in 1937. Here an assumed observation affects *when* the plane reaches its estimated line and the subsequent position, time, distance at the radio calls and fuel left. The preferred area changes substantially. All percentages below describe simulated weight under the specified assumptions. There is no location fix.

## Reproduce

Use Python 3.11+, curl and a C++17 compiler named c++. Internet access needed for Weems, Noonan, NOAA PSL wind subsets and a published map. Use 1 in place of 12 everywhere for a quicker test. Allow several GB locally for the full run. Files persist in sources. If modifying the model, use an empty cache for the affected stages.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy shapely pyproj pymupdf ephem pillow
python3 weems.py
python3 sight.py --count 12
python3 reports.py --count 12
python3 verify_leg.py
python3 sextant.py --count 12
```

## What an actual trial can tell us

* P. V. H. Weems, [Analysis of Bubble Acceleration Errors, figures 1–5](https://journals.lib.unb.ca/index.php/ihr/article/download/27832/1882520588/1882520834). One flight, September 30, 1935, an open cockpit, afternoon to evening. His eleven signed errors for groups of ten Sun measurements, in minutes of arc, were −23, −15, +13, −9, −8, −14, −4, +20, −10, +27, −11. Mean −3.09, mean absolute 14.00, population SD 15.15, RMS 15.46. On a line of position, a minute of arc corresponds to about a nautical mile along its normal. One group is one estimate. The 110 measurements are not 110 independent fixes.
* To check the scale, I transcribed the individual times and angles, interpolated the pilotage positions, computed geometric Sun elevations with PyEphem, then interpolated Weems’s refraction corrections. This gives an RMS of 17.42 for the eleven groups, or 17.61 using a standard sea level atmosphere instead. The printed means differ from my sums in five groups. In particular, reading II.9 as 46°35′ leaves a 12′ discrepancy in that group mean. The largest individual deviation becomes 192′ against 128 in the figure 5 caption. Scan legibility, copying, pilotage interpolation, differences of reduction and printing are all possibilities. I preserve both versions and also drop each group in turn.
* [Noonan’s own 1935 Pan American memo, PDF p.3](https://tighar.org/Projects/Earhart/Archives/Documents/Reports/NoonanPanAm.pdf#page=3) describes typical fixes within 10–15 miles. A fix can combine multiple lines. The aircraft, navigator, horizon, hour, observing conditions and number of sights may all differ. There is no reliable conversion here to a normal standard deviation for one particular dawn on the Electra. Weems’s mean error need not be transferable either. The sign-balanced case uses the observed magnitudes, with each sign equally likely.

## Flight test

1. Use [the R87 and paired fuel inputs](PAIRED.md). Generate twelve seeds beginning at 73409, increment 100. Each flight starts from a modeled position at 05:30–07:18 UTC. Carry actual and estimated motion separately. Allow either ship interpretation of the earlier sighting. Use ENE 15, 18 or 20 kt, E by N 20 kt or E 20 kt for the later forecast and both chart points. The design shares random numbers. The 13,873,878 retained dawn rows include weather replays of the same approaches. Normalize separately within each of 20 forecast × chart × ship groups in each seed, then average equally. This is a sensitivity design, with no historical frequency attached to any choice.
2. Hold the near-line course from 18:15 UTC. A hypothetical Sun observation updates the coordinate toward 067° to its true chart-relative value plus the error. Advance to zero with the forecast velocity. Keep a predicted intercept at 18:42–19:18. Use the actual integrated trajectory at that time as the first turn. Other variants observe at 18:30 or 18:45. A single assumed 157°/337° axis, its linearized normal and the observation times are approximations. No evidence is claimed that the particular sight occurred.
3. Fly alternating gamma-distributed search legs with equal initial direction chances, shape four and an individual mean uniform over 15–45 minutes. Correct for the forecast across the line, with actual motion from NOAA 20CRv3 and a discrepancy retained from dawn. Use paired speed and consumption to exhaustion. Apply the [radio and search filters](REPEATS.md) with a maximum 87 NM at the three strong calls, no greater than the 18:15 distance, continuous closest approach for island visibility, independent missed slots and 90% nominal detection inside the chart’s grey pixels. The [Nauticos chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg) is an illustration. Lane boundaries, gaps and actual detection are unknown. Baker’s visibility proxy (−36.88, −6.57) differs by about 0.27 NM from projecting the nominal island centre in the flat chart.
4. Use s toward 337°, b toward 067°, origin Howland 0.8067° N 176.6167° W, 60 NM per degree. Scan 20 × 20 NM windows at 1 NM intervals on a 380 × 240 NM grid. Include out-of-grid weight in the denominator. Verify every fixed-window sum directly against unbinned endpoints. The Python east/north integrator and C++ six-minute midpoint integrator differ by at most 0.029 NM per compared coordinate or range in 400 checks. Halving steps moves those endpoints at most 0.019 NM. They share inputs and assumptions. The zero-weather check agrees to 3 × 10⁻¹⁴ NM.

## Two ways of computing the comparison

First, draw errors and map every endpoint. Compare three **fixed** 20 NM windows from the earlier work. G is northwest (88, −12), E is east (14, 22), S is southwest of Baker (−48, −20). The last column instead optimizes location separately for each row. Values are percent of each row’s total retained weight.

| Flight assumption | G | E | S | Best 20 NM centre and share |
| --- | ---: | ---: | ---: | --- |
| 5′ normal SD | 6.392 | 1.280 | 5.793 | (89, −11) 6.452 |
| Printed, either sign | 3.222 | 2.878 | 3.910 | (−47, −23) 4.007 |
| Printed with original signs | 2.573 | 3.438 | 2.759 | (1, 19) 3.486 |
| Printed minus their mean | 3.212 | 2.582 | 3.287 | (−48, −23) 3.352 |
| 15.15′ normal SD | 3.663 | 2.608 | 4.015 | (−47, −22) 4.079 |
| Either sign, observation at 18:45 | 3.172 | 3.500 | 3.794 | (−48, −22) 3.820 |
| Either sign, no persistent extra wind on search | 4.038 | 4.577 | 3.072 | (16, 24) 4.703 |
| Either sign, half forecast correction | 1.584 | 0.497 | 2.050 | (14, −44) 4.885 |
| Either sign, hold compass headings | 0.507 | 0.002 | 0.570 | (14, −53) 4.710 |
| Either sign, ignore grey area | 2.377 | 2.140 | 2.835 | (14, −19) 4.141 |
| Either sign, ignore missed calls | 3.137 | 2.274 | 3.231 | (−48, −20) 3.231 |

The best sign-balanced square is near **0.064° S, 176.663° W**, about 19 NM southwest of Baker. The best 10 NM square in that run is centred at (−43, −20), 0.017° N 176.644° W, with just 1.163%. The 5′ scenario’s 20 NM peak is at 2.100° N 177.365° W. Do not read the rounded chart coordinates as survey precision. Within the sign-balanced case alone, the ENE 18 kt subset favors G among the three fixed alternatives, ENE 20 favors E and E 20 favors S. The equal weighting of forecasts matters.

Second, run **every** empirical group on each approach with the same leg plan. Sum before normalizing. Repeat including opposite errors and for the recalculated observations. This removes randomness in which empirical group a flight was assigned. Reuse the plans with a second normal error stream and vary only its scale.

| Full enumeration or normal scatter | G | E | S |
| --- | ---: | ---: | ---: |
| Printed, original signs | 2.582 | 3.458 | 2.735 |
| Printed, signs reversed | 3.816 | 2.382 | 4.820 |
| Printed, both signs | 3.229 | 2.879 | 3.905 |
| Recalculated, both signs | 3.138 | 2.960 | 3.595 |
| 5′ SD | 6.383 | 1.273 | 5.829 |
| 8′ SD | 5.549 | 1.667 | 5.545 |
| 10′ SD | 4.939 | 2.006 | 5.155 |
| 15′ SD | 3.726 | 2.607 | 4.184 |
| 20′ SD | 2.928 | 2.874 | 3.458 |

S exceeds G in all twelve seeds for both sign-balanced enumerations and leads all four fixed windows including the inshore control after dropping any one group from either series. S ranges 3.729–4.286% dropping one printed group. At 8′ normal SD the G minus S difference is 0.003 percentage point before rounding, with a **0.329 point** standard deviation across seeds. This is an approximate crossover. The [earlier 15 NM comparison](PAIRED.md) perturbed positions directly, under a different final-leg and forecast model. Here a measurement error alters intercept time and the wind can move the aircraft across the line after the turn.

The six-minute integrator holds the weather at the boundary outside its space and time table. 0.012% of sign-balanced weight uses that rule, rising to 20.18% with consumption reduced by 8%. Fuel is censored at 259 minutes after 20:13. Interpret the low-consumption extreme cautiously. The simulated final locations assume no diversion or return, no early ditching, no successful island landing and no independent second navigational correction. Shared modeling assumptions can dominate the repeatability reported here.

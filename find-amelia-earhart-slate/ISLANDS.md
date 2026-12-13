# What would the island parties have noticed?

[Daniel Cooper’s report, PDF pp.76–78](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/407_PI_17_37E_Box96_File_580_81_January_June_1937_inclusive.pdf#page=77) gives two different tests. Section 5(e) records no aircraft heard on either island. The next page distinguishes poor viewing from north and west of Howland from better viewing from the east or south. It also mentions the pilot’s limited view to the right. These comments describe the observer’s assessment and include speculation. They supply no detection curve, clocked watch for Baker or exact cloud boundaries.

## Reproduce

Use the same setup as [the steering tests](STEERING.md), Python 3.11+, C++17, curl and public internet access. The NARA download is about 79 MB. Inspect the scan itself. Both new studies run without the steering cache. The pass check extends R132, and R178–186 motivate testing observation timing separately.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow shapely pyproj pymupdf
python3 passes.py
python3 report_watch.py
python3 sectors.py
python3 leg_checks.py
```

## A close pass is not required

Start with [the dawn flight model](DAWN.md). Count an approach during the entire period from 18:15 to exhaustion, including after 20:13. Compute the continuous closest point and seconds inside circles for every straight subsegment. Use horizontal distance to the two comparison points, without altitude, engine noise, wind propagation or human hearing assumptions. Model 18 cases using three sight laws and six steering policies. Below, use the sign-balanced 1935 errors, full forecast correction, the original visibility weights and a mixed initial direction.

| Endpoint window | Either island within 3 NM | Either within 5 | Either within 10 | Either within 15 | At least a minute inside 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Northwest G | 3.46% | 6.48% | 25.36% | 52.10% | 5.98% |
| East E | 3.01% | 6.17% | 23.87% | 55.60% | 5.91% |
| Southwest of Baker S | 3.52% | 8.31% | 36.81% | 73.02% | 7.72% |
| Smaller Baker (−43, −19), 10 NM sides | 3.26% | 6.39% | 38.42% | 88.58% | 6.19% |

These are fractions of modeled weight *within each endpoint window*. The time threshold uses cumulative seconds. In S, 36.00% ever come within 10 NM of Baker, but only 15.32% have their closest Baker moment by the final call and within 10 NM. Inside ±5 min of 19:30 UTC, 7.92% come within 10 NM of Baker. At 20:30 the figure is 8.66%. Neither watch is known to exist. No negative report is converted into proof of a missed crossing.

As a stress test discard every flight passing within a fixed radius of either island at any time, **without renormalizing**. At 5 NM G, E and S retain 3.013, 2.701 and 3.585% of the starting total. At 10 NM they retain 2.405, 2.191 and 2.471%. S still beats G in 10/12 seeds. At 15 NM S falls below G in all twelve. This is an intentionally strong additional screen. Starting **without** the aircraft's own island visibility penalties and discarding 10 NM passes instead gives G 1.285, E 1.657 and S 1.306%. The ranking already depends on the original sighting treatment.

## Look in every direction along each leg

The [earlier chart model](REPEATS.md) checks Howland visibility on a single closest encounter with 8 NM on the Sun side and 20 NM on the other. A route could also have passed through clearer sky at a slightly larger distance. Split every segment crossing the boundary between the two sectors. Use the best opportunity from either side throughout the flight. For Cooper's directional description use 20 NM from the southeastern half, 10 NM from the northwestern half. Vary the clear half's axis from 135° true to 115° and 155°. Use the same ramp as before, from 90% penalty below a third of the radius to zero at the outer edge. Separately test 20 NM on the pilot’s left and 10 NM right using the direction of ground travel. The combined control takes the weaker of the two best opportunities, which could occur at different times.

| Sign-balanced cases, normalized anew | G | E | S | Best 20 NM s, b |
| --- | ---: | ---: | ---: | --- |
| Single nearest, Sun split | 3.222% | 2.878% | 3.910% | −47, −23 |
| Best of all visits, Sun split | 3.339% | 2.725% | 4.070% | −47, −23 |
| Southeast clear | 2.951% | 3.085% | 3.638% | −48, −24 |
| Pilot’s side alone | 2.631% | 3.234% | 3.444% | −48, −24 |
| Weaker of both | 2.848% | 3.173% | 3.494% | −48, −24 |
| Southeast clear plus no 10 NM passes | 3.107% | 3.089% | 3.374% | −47, −27 |
| Southeast clear, ignore sonar illustration | 2.212% | 2.333% | 2.677% | 19, −21 |

This reverses the G vs E order without eliminating the southern peak. Rotate the clear sector by 20° either way and the peak stays south. But with 5′ sight SD the southeast-clear maximum is (89, −11), and retaining signed errors gives (3, 19). At the 15 NM stronger Baker visibility setting the fixed E square exceeds fixed S while a nearby southern square is best. Report both optimized and previously fixed comparisons.

For a numerical check I separately sampled 40 synthetic 13-leg tracks at 0.036-second intervals. Maximum differences were 0.00071 NM for closest approach, 0.103 seconds for cumulative time, 0.00247 NM inside the two clock windows and 0.00249 NM for visibility sectors. These check the geometry. They do not calibrate detectability. Aircraft and witness positions, terrain, visibility, reporting and duration of the watch remain uncertain. Baker's modeled centre differs by roughly 0.27 NM from the other flat-chart island proxy.

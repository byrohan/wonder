# What if she really was circling?

One or three full turns near the 19:28 GMT call leave the leading 20 NM square southwest of Baker in the main comparison. **Circling continuously from the estimated line intercept until 19:30 shifts the peak northwest of Howland.** Even then the two areas are close in score, unless a separate interpretation of the signal strengthens the northern case.

The [radio history](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Worldflight/finalflight3.html) describes problems reading the original circling entry and reconstructing signal strength. The [July 2 dispatches](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=12) and [Thompson transcript](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=42) do not supply a duration or a measured range. A report of circling could also describe a search with reversals. Radio strength depends on propagation, antenna orientation and reception conditions.

## Controlled change

Fly the same [banked approaches](NIGHT.md). Track the navigator's estimate using the forecast while following the true simulated trajectory in the modeled weather. Keep fuel, heading change rate and time on the clock during circles. Set the turn direction by one shared fair draw. In the main case bank at 20°, use equal initial direction chances, gamma leg times, empirical sight errors and no extra predawn fix. Each circuit returns to the same *air-relative* position. In geographic coordinates the wind carries it away. The code treats turns as level at fixed speed and does not add a turn-specific fuel penalty.

A fixed count aims to centre the revolutions on 19:28:30, finishing an ongoing turn first. A long hold starts at the predicted line intercept and completes whole circuits until the named time or later. All ordinary reversals follow the same rules as before. The last column below always measures the **same** square at s −48, b −26. Values are percentages of normalized simulation weight. Centre pairs use the [Howland frame](NIGHT.md).

| Hold | Range assumption | Mean hold, min | Mean b drift in hold, NM | Best centre | Best share | Southwest share |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| None | Basic | 0 | 0 | −48, −26 | 3.240% | 3.240% |
| One | Basic | 2.21 | −0.64 | −48, −26 | 3.311% | 3.311% |
| Three | Basic | 6.62 | −1.94 | −48, −26 | 3.384% | 3.384% |
| To 19:30 | Basic | 34.04 | −10.70 | 58, −34 | 4.105% | 3.993% |
| To 19:45 | Basic | 49.09 | −15.30 | 58, −34 | 4.339% | 4.273% |
| None | Closest at 19:28 | 0 | 0 | −48, −28 | 3.113% | 3.077% |
| Three | Closest at 19:28 | 6.62 | −1.94 | −48, −26 | 3.488% | 3.488% |
| To 19:30 | Closest at 19:28 | 27.07 | −7.35 | 90, 8 | 3.995% | 1.178% |
| To 19:30 | Joint soft test | 25.35 | −6.86 | 88, −18 | 3.326% | 3.250% |

A stricter distance test selects a different mix of approach times and winds. A nearby argument such as “she circled, therefore she must have ended north” fails. With an Achernar–Venus fix and 5′ errors, even the basic long hold to 19:30 gives a **southern** maximum at (−48, −24), 7.402%. A first leg toward estimated Howland followed by widening bounds instead puts the main no-hold peak at (72, −28), 5.397%. A single reversal and no more reversals can move the main peak to (−202, −26). That last treatment puts 97.8% beyond 100 NM.

## How to read the data

[orbits.csv](orbits.csv) gives 1,392 rows from the same twelve seeds. Each row combines a sight pair or control, sight error, leg policy, circling policy and evidence rule. The basic screen uses 87 NM at the loud calls and no farther than at 18:15, plus visibility, silence and illustrated sonar coverage as in [NIGHT](NIGHT.md). In the strict order test, distance at 19:28 must be below both 19:12 and 20:13. The soft comparison multiplies the two factors 1 / (1 + (r₂ / rᵢ)²) for the other calls, using at least one NM for the denominator distance. No operator's volume estimate was calibrated as a range.

For the joint soft test also give more weight to agreement with approximate reports of 200 and 100 miles at 17:45 and 18:15, a small estimated range at 19:12 and a small estimated cross-line displacement at 20:13. The first estimate extrapolates half an hour backwards at the 18:15 forecast velocity. The second includes the Sun correction. The three Gaussian scales are 25 statute miles for each early distance, 20 NM for the later range and 5 NM for the later displacement. These are sensitivity choices. Additional rows vary units, timing relative to the sight, tapering, hearing and visibility assumptions. Conditioning on several related interpretations can overstate the information in the transmissions.

The first three fixed columns still measure (88, −12), (14, 22), (−48, −20). SW measures (−48, −26) and WestNW measures (74, −27). The latter is offset by one NM from the 2 NM grid along one axis, so a fixed value can exceed the gridded maximum. All these fields are fractions. Blank map fields indicate cases where only the fixed alternatives were calculated. Use a 4 NM mesh over a wider domain for one-reversal cases and retain off-grid mass. The effective sample size measures concentration of weights on simulation rows. It cannot account for shared early flights, related models or historical uncertainty.

## Checks

* No-hold fixed scores agree with the original kernel for all four approach groups. The pooled grids differ by less than 10⁻⁹ per cell. Constant winds give the predicted circular drift and dead-reckoning identity in 1,332 tests.
* A finer integration at 4,351 sampled starts per policy changes the checked quantities by less than 0.008 NM across nine policies. The possible terminal weather clips are counted. The largest mean clip fraction across rows is 1.16%.

Use the [NIGHT environment](NIGHT.md). The first two commands can be run without the main study's output.

```sh
python3 check_orbits.py
python3 orbits.py --count 12
python3 orbit_report.py --count 12 --csv sources/night/full-orbits.csv
```

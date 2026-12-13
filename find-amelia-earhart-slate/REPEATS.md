# How stable is the best square?

Olive combined radio range, missed radio calls, eyesight, fuel and a published sonar illustration in Wonder R284. The original output puts an eastern square first. I measured how much of that ranking survives a new draw from the same flight model.

## Run

In this folder with Python 3.11+, curl and internet access, use the commands below. For a quick test substitute 2 for 256 everywhere. Results quoted here use all 256 runs, around 1.9 GB of local cache and roughly fifteen minutes on the test machine. The approach distribution, radio field curve, published table and chart are small checksum-verified public downloads. No NOAA drifters are needed here.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow pyproj pymupdf shapely
python3 repeat.py --count 256
python3 ranking.py --count 256
python3 dependence.py --count 256
python3 bounds.py --count 256
python3 gap.py --count 256
python3 window_test.py --count 256
```

* I copied the relevant constants and simulator from [Olive's R284 where.py](https://github.com/byrohan/wonder/blob/c6f26e03a651b07cfdaae32c786a917f01099bee/find-amelia-earhart-olive/where.py) into olive_core.py. The change is to return individual endpoint coordinates, time, prior weight and missed slots. repeat.py uses Olive's four published arrays of approach positions, 60,000 each. It replays the original random seed 1937 and 255 further seeds (integers 1938–2192). The same inbound arrays are used each time. The 61,440,000 simulated flights measure variation **after** the inbound calculation.
* ranking.py measures the chart anchors and segments the largest grey component per R244. It compares assigning each 2 NM pixel to a single square, assigning the individual endpoints to squares while retaining the pixel-level sonar fractions, and testing the unrounded endpoints directly against both the squares and the [chart](https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg). Only the first two use the original map limits. The third keeps every endpoint. For direct tests the corrected scale is 4.786 pixels per NM and the rotation about 0.75° clockwise. Pixel membership is a weak surrogate for an actual sonar lane.
* The simulation retains the original strong-call cap of 87 NM, range ordering, glare, 18 NM standard deviation across the 157/337 line, endurance distribution and turning behavior. Coordinates are local NM along 337° (s) and 067° (b), with a common origin at Howland, 0.8067° N, 176.6167° W. An additional check interprets the same chart positions on WGS84 with Rose's R297 origin instead. A 10 NM square has sides of ten nautical miles and an area of 100 square nautical miles.

## The first square changes

I recovered all 40 published entries to their printed precision. With the original seed, 80.91% of weight is down by 21:15 GMT before applying sonar, and the chart would have detected 36.34% under the assumed rates. On the original 2 NM grid the eastern winner had 1.264%. It came first only **5 times out of 256** and its median rank was 12. A came first 95 times, had a median rank of 2 and was always among the first 20.

Bypassing the 2 NM grid and using each simulated position directly gives the results below. Relative to the original list, a typical single run retained 17 of the first 20 cells. These are fractions of the simulated weight remaining after the filters. They are conditional on modeling choices shared across runs.

| Location | s, b | Pooled share | First in runs | In first 20 | Median rank |
| --- | --- | ---: | ---: | ---: | ---: |
| Northwest A | 85, −15 | 1.247% | 109 | 256 | 2 |
| Southwest of Baker | −45, −15 | 1.210% | 55 | 256 | 3 |
| Near east | 5, 15 | 1.183% | 26 | 256 | 4 |
| Alongside A | 85, −5 | 1.170% | 31 | 256 | 5 |
| Original eastern winner | 5, 25 | 1.061% | 6 | 245 | 11 |
| Northwest B | 75, −25 | 1.016% | 0 | 227 | 14 |

The original eastern winner beat A in only 21 trials using direct positions. Its mean deficit was 0.186 percentage point, with between-run standard deviation 0.126 point. The original 40 collectively retained 37.58%, very close to the best 40 selected after pooling (37.66%). The shortlist is much more repeatable than its order.

## Six missed radio calls need not be independent

Condition on the [radio log](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOLOG/RAD0702.PDF) interpretation in R274/R284. There are six future schedule slots at 20:45, 21:15, 21:45, 22:15, 22:45 and 23:15. Assume the same joint law of potential contacts for all paths, independent of the fuel draw. Only count slots the aircraft survives to, retaining the minute stepping in where.py.

The nominal chance of a logged contact at each slot is 0.36 or 0.72, alternating. Between slots, inability to transmit or a change in the crew's calling practice could persist. Two distinct questions are useful.

1. Hold the individual rates fixed. Let p[k] be the chance of missing all first k calls. Then p[0] = 1, p[1] = 0.64, and 0.28 ≥ p[2] ≥ ... ≥ p[6] ≥ 0. Every such vector is a mixture of just **six** extreme vectors, in which a prefix of the last five entries is 0.28 and the remainder zero. For each vertex, bounds.py explicitly solves for a joint distribution on the 64 possible binary contact sequences with exactly these probabilities and marginals. This proves the envelope is attainable. Positive-denominator ratios of linear functions attain their extremes at these vertices.
2. Change the rates as well. With probability f let the aircraft fall silent for *all* subsequent slots, otherwise use the independent model. This multiplies the pre-silence flight weight by f + (1 − f) × p[k]. Alternatively, keep uncertainty in the transmission probabilities by integrating independent Beta(4,1) and Beta(2,3) distributions for quarter past and quarter to, drawn once per flight. Those distributions follow from a uniform prior and three previous slots of each type in R274. Keep the ship logging probability at 0.9.

| Assumption | Down before 21:15, prior to the sonar test | After sonar non-detection |
| --- | ---: | ---: |
| Independent as in R284 | 80.67% | 78.07% |
| Integrated transmission rates | 78.67% | 75.67% |
| All joint laws at fixed marginal rates | 47.29–98.73% | 41.34–98.61% |
| 10% chance of going silent | 62.56% | 57.47% |
| 20% chance of going silent | 51.47% | 45.89% |

The fraction before 21:15 falls to half at f=0.217 before sonar and 0.159 afterward. Neither number is an estimate of equipment failure. The extremes include intentionally unrealistic dependence. The individual contact rates themselves are based on very few observations.

**A is more stable than the clock inference.** At the original navigation weights and 90% assumed detection on grey, A is at least 98.47% as strong as the leading 10 NM square under every one of the fixed-rate contact laws. It is always in the top three, as is the square southwest of Baker. For any competitor the difference in weight is linear in the six vertex weights, so a cell that never beats A at any vertex cannot do so inside. Allow any prior mixture of the four navigation cases too and A can rank 27th. The best worst-case ratio then falls to 70.32%, at s5 b15. These bounds apply to the pooled simulation only.

## Doubling the side length

For comparison with Rose R292–297, sum all endpoints in sliding 20 NM squares on a 2 NM lattice. Repeat at 0.5 NM. The integral image uses half-open bins aligned to every tested boundary. The entire exterior and boundary band together hold under 19% of the leading square's weight for the coarse-grid detection sweep, so no off-map window could lead. All weights, including the distant tails, enter the normalizations.

| 20 NM window | s, b | Chart frame | With R297 WGS84 origin |
| --- | --- | ---: | ---: |
| Eastern peak, coarse scan | 14, 22 | 4.522% | 4.538% |
| Northwest gap | 88, −12 | 4.405% | 4.420% |
| South peak after excluding overlaps | −48, −20 | 4.297% | 4.294% |
| R297 southern | −48, −16 | 4.148% | 4.157% |
| R297 inshore | 2, −14 | 2.619% | 2.622% |

The WGS84 check retains the simulated longitudes and latitudes and changes the measurement of window membership to use 0.807176° N, 176.617361° W. The gap beats the R297 southern window 222 times in 256 but beats the eastern one only 66 times. The two southern windows overlap heavily. Their weights cannot be added.

The finer chart-frame optimum is s13 b22 (4.525%). The empty 8 NM radius circle from [the source audit](SEABED.md) contains 2.35% in its original WGS84 frame. The highest 20 NM square never centres within 8 NM of the gap in 101 tests varying assumed detection on grey from 0% to 100%. At 50% it centres on s2 b−14. The lack of a northwest winner persists if the four navigation groups are instead normalized separately and then given equal weight. Other flight models, notably R292, put more weight on the northwest. That discrepancy merits testing. A gap in the depth grid provides no additional evidence that an aircraft is there.

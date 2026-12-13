# Which missing observation could change a search?

**A direction from Howland to the plane at the last call is more useful here than a precise range or the remaining flight time.** This is a comparison of possible records. No bearing has been recovered. In particular a report that the plane was flying north does not tell us that it was north of Howland.

I extended [Wonder R365 and R369](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) to the [local wind, drift](FEEDBACK.md) and [parallel search](LADDER.md) hypotheses. The [study of the July 2 northwest relay, R218](https://github.com/ethanllai0409/wonder/blob/269e74a985575e2e0a3f59fcba29f7a2ff53568d/find-amelia-earhart/RELAY.md) is a reason to insist on a time, source and actual measurement before applying any such label.

## Choose one square after receiving one clue

Use 18,506,796 dependent approach rows on seeds 156–171. Hold out a whole four-seed block at a time, including all replays of the same inputs. On the other three blocks, for each possible clue value, choose a 20 NM square maximizing the **joint** weight in that square with that value. On the held block sum that joint weight across values. A flight receives just the one square chosen for its label. Repeat for all four held blocks and average. Clues with more bins can convey more information.

| Hypothetical knowledge | Reversals only | Equal family mixture | Parallel steps only |
| --- | ---: | ---: | ---: |
| None | 3.30% | 2.22% | 3.09% |
| First direction flown | 3.84% | 2.46% | 3.27% |
| Which route rule | 3.85% | 5.33% | 6.80% |
| Eight remaining flight time bins | 3.71% | 2.34% | 3.29% |
| Eight distance bins at 20:13 | 4.21% | 2.97% | 3.86% |
| North or south at 20:13 | 5.00% | 3.03% | 3.94% |
| East or west at 20:13 | 5.69% | 3.61% | 5.67% |
| Four undirected axes at 20:13 | 5.74% | 4.11% | 5.89% |
| Eight sectors at 19:30 | 7.06% | 4.43% | 6.38% |
| Eight sectors at 20:13 | 9.32% | 6.23% | 7.65% |
| Same, 75% correct and otherwise either neighbour | 8.14% | 5.22% | 6.62% |
| Same, 50% correct and otherwise either neighbour | 7.04% | 4.36% | 5.81% |

At equal family weight, the perfect final sector adds **3.99–4.04 percentage points** on the four held blocks. Knowing just which side of the north–south meridian the plane was on at 20:13 adds 1.38–1.41 points. The all-block choices for a western and eastern answer respectively are (72, −28) and (12, 24). A reliable route record could be more useful than an ambiguous or noisy bearing, particularly if the plane changed lines.

## Scope and replication

Use the basic [approach](ISLAND.md) without the extra predawn fix. The first family includes ordinary reversals, a hold through 19:30, drift with position revision and a fresh Sun correction. The second has ±8 and ±16 NM steps. Within each family weight rules, three wind methods (local, fitted, persistent), forecasts, chart choices and ship variants equally after the basic filters. Mixtures are comparisons, with no historical odds assigned. The additional `near` experiment applies [two range conditions](CLOCKS.md) after mixing.

Bearings are true from Howland to the modeled position. Sector 0 centres on north and numbers increase clockwise in 45° increments. Axis labels combine opposite sectors. Range bins divide 87 NM into eighths with overflow in the last bin. Time bins are 15 minutes with a last group of 105 minutes or more. The field `move` encodes changes in easting since 19:30 with cuts at −10 and 10 NM. The analysis checks that each clue partition sums to the same ground map, including after introducing errors. The grid is spaced at 2 NM, with outside tails still counted in the denominator.

```sh
python3 bearings.py --small --n 4000
for first in 156 160 164 168; do python3 bearings.py --first "$first" --count 4; done
python3 clue_report.py --out sources/clue
```

[Held-out scores](clue.csv) and [pooled choices](clue-centres.csv). In the latter, `captured` is joint weight, `onGrid` is the fraction with this label within the finite map. Conditioning additionally on remaining fuel can have a small negative held-out effect from sampling variation.

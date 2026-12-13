# When would a northwest report change the ranking?

**The time and the meaning of “northwest” matter.** Under the main forecast assumptions a northwest position at 19:30 UTC leaves an eastern endpoint competitive. A reliable northwest position at 20:13 would favour the northwestern square much more consistently. I found no measured direction at either time.

## What survives in the record

[Wonder R218](https://github.com/ethanllai0409/wonder/blob/269e74a985575e2e0a3f59fcba29f7a2ff53568d/find-amelia-earhart/RELAY.md) distinguishes a northwest story on Howland from the later recall and shows why the earlier message cannot be dated to an individual call. In its [July 3, 01:32 UTC message](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF#page=18) Itasca explicitly reported lacking a bearing. It proposed a passage north and west around 08 ship time, followed by a possible ending in a sector extending clockwise from 337° to 090°. That sector includes the northeast. See the earlier [island comparison](ISLAND.md). Treating that interpretation as an independent measurement risks counting the same radio and visibility information twice.

## An experiment with a hypothetical report

Compare the 20 NM square at the eastern midpoint (20, 28) and G2 on the northwest rim (88, −16), fixed in [FOCUS](FOCUS.md). Without the added report the eastern square leads in all nine combinations of regional winds and predawn fixes, with 3.31–4.23% versus 1.74–2.71%. Give a flight in the stated quadrant at one time three or ten times its prior weight relative to other flights, then renormalize. For the last two columns take the limiting case of accepting matching flights only.

| Time or interpretation, July 2 UTC | Weight initially matching | Cases where G2 leads at 3× | At 10× | Ending in northwest if report exact | Ending in northeast if report exact |
| --- | ---: | ---: | ---: | ---: | ---: |
| Northwest, 19:12 | 35.31–44.38% | 2/9 | 6/9 | 49.53–58.01% | 14.89–29.70% |
| Northwest, 19:28 | 36.61–41.47% | 2/9 | 6/9 | 55.78–61.83% | 14.89–27.39% |
| Northwest, 19:30 | 36.69–41.46% | 2/9 | 6/9 | 56.31–62.10% | 14.86–27.18% |
| Northwest, 20:13 | 30.73–37.91% | 6/9 | 9/9 | 72.18–75.01% | 9.50–17.68% |
| Within 22.5° of 315°, 19:30 | 16.41–20.75% | 6/9 | 9/9 | 73.50–75.76% | 4.13–10.83% |
| Within 22.5° of 315°, 20:13 | 14.16–20.57% | 8/9 | 9/9 | 84.12–86.88% | 1.37–3.46% |

Even a perfect northwest quadrant at 20:13 puts just **4.61–6.22%** of the simulated outcomes inside G2. Tightening the hypothetical report to the 45° sector gives 9.07–9.91%. The position refers to the plane as seen from Howland. An aircraft course and a bearing with an unresolved opposite direction are separate questions.

For the earlier 19:30 quadrant, six cases switch at factors of 1.77–3.65. In the three [island and cutter](ISLAND.md) cases the eastern square stays ahead even if we keep only the matching flights. At 20:13 the nine thresholds range from 1.41 to 6.05. The counts at 3× and 10× in both quadrant tests repeat on each half of the seeds. At 75% forecast wind compensation or with a hold through 19:30, G2 leads all nine corresponding cases at 3× at either time. Some already prefer G2 without the report.

## How to repeat it

Use [LADDER](LADDER.md), [FOCUS](FOCUS.md) and the original [seabed treatment](TERRAIN.md). The separate [R385 sensitivity](RIM.md) concerns the graphic registration, which is held fixed here. In each of 16 new seeds use five forecast winds and two chart cases. Normalize each ship alternative after flight, light, island, radio and survey filters. Average the normalized results, then apply the hypothetical report. The 18,522,720 generated approach rows are shared across scenarios. They carry no independent historical evidence.

Let E and G be baseline square shares, and e and g their joint shares with the report condition. For relative factor L compare E + (L − 1)e with G + (L − 1)g. Both have the same normalization. In [the output](northwest.csv) `tie` is 1 when G2 already ties or leads, `never` if the condition cannot reverse the lead, or 1 + (E − G)/(g − e). `support` is the initial matching fraction. The numeric suffixes on `mid` and `G` give the finite-factor cases. The unsuffixed location fields condition on a perfect report. `NW30` limits the quadrant to 30 NM, `axis` includes the opposite 45° sector and `nearBoth` uses the two extra ranges in [CLOCKS](CLOCKS.md). All scenarios are tested one at a time.

```sh
python3 northwest.py --small --n 4000
for first in 188 192 196 200; do python3 northwest.py --first "$first" --count 4; done
python3 northwest.py --out sources/northwest
```

See [CLUES](CLUES.md) for a held-out comparison that lets the selected square change freely with the clue.

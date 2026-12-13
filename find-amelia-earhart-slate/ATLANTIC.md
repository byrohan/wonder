# Which miles, and as of when?

**The Atlantic chart supports a planning speed in statute miles per hour. There is also a plausible nautical distance on the same sheet.** Treating the July radio calls as exact, simultaneous range readings would give them more precision than the record warrants. The time attached to the first of the two estimates matters as much as the choice of units.

## An independent scale check on June 7

I digitized the [restored South Atlantic chart, PDF p.2](https://tighar.org/Publications/Books/FindingAmeliaNotes/Maps/SouthAtlantic.pdf#page=2), credited to the Purdue Earhart Collection. The June flight was from Natal, Brazil to Saint-Louis, Senegal, with Dakar the planned destination. Compare the two handwritten notes reproduced in [Ric Gillespie's *The Wrong Navigator*, printed pp.10–11](https://tighar.org/Publications/TTracks/2020Vol_36/TIGHARTracks36_02_April2020.pdf#page=6).

1. Seven readable pairs of distance labels all sum to **1,871**. The hourly advances are 150. Fit the graticule in pixels, refine the tick positions using image density across the strokes, then measure WGS84 distances fixed by the grid. The six intervals between these labels average **129.21 NM or 148.69 statute miles**. Adding the outside two gives 147.62 statute miles. Every interval fits statute miles better. Perturb the two outside endpoints independently by up to ten pixels per axis in 3,000 trials. Their separation divided by eight stays between 126.25 and 130.08 NM.
2. Check the total with present-day field coordinates at [Natal, SBNT](https://aisweb.decea.mil.br/?codigo=SBNT&i=aerodromos) and [Dakar, GOOY](https://aim.asecna.aero/html/eAIP/FR-_13AD-2.GOOY-fr-FR.html). These are proxies. They give 1,625.58 NM or **1,870.68 statute miles**. The planned total agrees better than the individual cumulative distances in [the table](atlantic.csv). There can be 19 statute miles of discrepancy on one side, offset by the other side.
3. I read the handwritten number near the first bend as **1017**. The 2020 discussion uses **1,071**. Keep the distinction visible. The circled point near what looks like 14:15 is about 8.691° N, 26.518° W, or **1,016.73 NM** from the Natal proxy. In statute miles it is 1,170.03. A ten-pixel perturbation per axis gives 1,008–1,025 NM. The nearby intersection on the 13:41 horizontal instead gives 940.78 NM or **1,082.63 statute miles**, fairly close to 1,071. No line unambiguously assigns the number to a point.
4. The note to Earhart reports an average of 147 mph and describes a change of course following a second observation. Take [03:15 local](https://www.thisdayinaviation.com/7-june-1937/) plus three hours as the departure. The straight distances at 13:41 and 14:15 would give 145.65 and 146.25 statute mph respectively. From crossing to circle is 75.95 NM in 34 minutes, equivalent to 154.23 statute mph. At the later circled position near 17:00 the steep line has a grid angle of about 21.6° clockwise from north. The perpendicular to the calculated Sun direction is 19.9° modulo 180°. The slope is compatible with another observation.

The chart and note make both a change of course after observing the Sun and use of statute mph credible. The second distance convention is a possibility. The placement of the writing, the exact times, the correspondence between marks and observations and the modern reference locations all matter. The apparent sub-mile match cannot settle the meaning of the writing. No inference about July depends on accepting it.

## Eight possible clocks on July 2

The [Itasca radio log](https://www.archives.gov/files/college-park/highlights/6210268-2016-002-ac.jpg) and [Jacobson's discussion](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Worldflight/finalflight3.html) motivate tests of 200 and 100 miles. There is precedent for uncertainty between a reported and projected position time on [the March flight](https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Worldflight/prepdepart.html). [Chater](https://tighar.org/Projects/Earhart/Archives/Documents/Chater_Report.html) records knots on departure day. None establishes a particular reporting lag or a speed over the ground for the final approach.

Suppose the first estimate described a position at 17:30 and the second was current at 18:16. Closing 100 miles in 46 minutes implies 130.4 of those miles per hour. For statute miles that is 113.3 kt. Using 31 minutes would require 193.5 mph, or 168.2 kt. These are rates of change of **estimated distance**. A fresh fix, rounding or a turn breaks the simple speed calculation.

Take 20,834,340 dependent approach rows on 18 new seeds. For each unit and clock compare estimated range with 200 and 100 using a Gaussian scale of 25 of that unit for each. Average the product over flights already passing the [basic search model](CLOCKS.md) with the [terrain treatment](TERRAIN.md). Give the three approach choices and three wind transfers equal shares. Take the full hypothetical 18:15 correction. All times are UTC. Scores run from zero to one. A high score means better numerical agreement under this test. There is no calibrated error model.

| First estimate | Second estimate | Statute | Nautical |
| --- | --- | ---: | ---: |
| 17:45 | 18:16 updated | 0.275 | 0.179 |
| 17:45 | 18:16 without updating the range estimate | 0.307 | 0.172 |
| 17:30 | 18:00 | 0.310 | 0.297 |
| 17:00 | 18:00 | 0.154 | 0.341 |
| **17:30** | **18:16 updated** | **0.420** | **0.413** |
| 17:00 | 18:16 updated | 0.183 | 0.345 |
| 17:45 | 18:00 | 0.092 | 0.066 |
| 17:44 | 18:11 | 0.269 | 0.161 |

* The winning pair stays first under either unit with a 50-mile scale or hard ±25 limits. But in the subset with no extra predawn fix the nautical result favors 17:00 and 18:16, 0.339 against 0.306 for 17:30 and 18:16. The alternative without an 18:15 correction can also score well. There is no observation that selects 17:30. The range pair alone has little power to pick a location.
* Under the two low-altitude transfers using surface observations, three approaches, eight clocks and two units, the best common 20 NM square is **(16, 24)**, near 1.208° N, 176.353° W. It has 2.41–4.68% of the weight and at least 67.17% of each case's best. Add the old persistent wind error and the best single compromise falls to 35.83% efficiency. Two disjoint squares at (88, −18) and (16, 26) yield 4.50–6.61% of total weight in those 144 cases. As in [ISLAND](ISLAND.md), s points toward 337° and b toward 067° from Howland, in NM.

## Reproduce

Use the dependencies in [ISLAND](ISLAND.md) including the cached approach inputs, PyMuPDF and PyEphem. See [feedback.py](feedback.py) for the three approach identifiers and wind modes. The estimated track at 17:00 comes from the saved position before a possible 17:12 reset. From 17:30 use the 18:15 pre-observation estimate and its velocity. At 18:16 allow the selected cross-line adjustment. The earlier plotted positions do not use a later Sun correction.

```sh
python3 atlantic.py --csv sources/atlantic.csv
python3 delays.py --small --n 4000
for first in 94 100 106; do python3 delays.py --first "$first" --count 6; done
python3 correction_report.py delays --out sources/delays
```

In [delays.csv](delays.csv) select names containing `_take_` and ending in `_plain` for the table. Average `retained` by clock and units. `givenFirst` and `givenSecond` divide the paired soft score by one soft score. `near` further imposes the [two late range conditions](CLOCKS.md). `cascade` doubles the scale. `round` and `hard` impose ±50 and ±25. Some hard cutoffs leave zero weight, with conditional values left blank. `r1` and `r2` are always in NM. Table rows share flights and overlap. The effective counts describe weight concentration only. [Forecasts](delays-forecasts.csv) break out selected cases.

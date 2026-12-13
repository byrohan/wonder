# A date-line signature in the Lexington weather reports

The [Navy account, pp.70 and 88](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf#page=88) mentions one unidentified steamer during the search flights. Planes saw it at 04°38′N 177°32′E on July 16 in the morning. Two marine weather records lie just **8.2 NM** from that point. Both are US Navy reports. Their dates and the carrier's route reveal a trap for anyone using these observations to identify a ship or validate historical weather.

### How to reproduce

In this folder, run the commands below. The program downloads two public monthly archives and one six-page track reconstruction into `sources` and checks SHA-256 digests. About 25 MB. No account needed.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy pymupdf
python3 ocean_logs.py
```

* Read the core lines of [NOAA ICOADS R3.1.0, final-untrim](https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/) for June and July 1937. Exclude separate attachments without a core, and require a day and position. [IMMA1 description pp.3–4 and 33](https://www.ncei.noaa.gov/pub/data/vosclim/R3.0-imma1_short.pdf#page=3) defines UTC fields, deck numbers and US Navy Monthly Aerological Record deck 281. Longitudes in 0–360°E. Use 60 NM per central degree except where explicitly matching R15.
* For the carrier comparison, take all deck 281 entries dated July 12–20 between 5°S and 12°N and 172–192°E. Use [R. Jacobson's reconstruction, LEX.PDF](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/LEX.PDF), reading **GMT**. Interpolate linearly in latitude and unwrapped longitude. Compare only rows within the reconstruction for all three candidate times. Ship positions between fixes are modelled, and the source behind the reconstruction may share observations with these reports.
* Test each report at the printed hour with zero, +24 and −24 hours. Split at 180° before comparing. A ship holding a single zone across the date line and a later conversion using longitude could produce a step. The cause and place in the processing chain are unknown. The IDs in the output are observation identifiers. These deck 281 reports lack a definite ship ID.

| Longitude | Reports | Median NM at −24 h | As printed | +24 h | Nearest match |
|---|---:|---:|---:|---:|---|
| 172 to <180°E | 10 | 196.5 | 207.8 | 50.1 | All 10 at +24 h |
| 180 to 192°E | 7 | 395.5 | 53.4 | 269.8 | All 7 as printed |

Vary the nominal hour by ±30 minutes and the same preferences hold. One extra eastern report qualifies with the earlier hour. Compare the nine western positions that align with starred ship rows at +23.5 h. Their median separation falls from 205.5 NM at −0.5 h to 52.0 NM. These are repeated samples of a moving group, so independent-trial significance tests would be inappropriate.

**The grid matters too.** For the ten western rows only, at +23.5 h, rounding each ship coordinate to the nearest degree and adding 0.5° predicts eight pairs exactly. Flooring then adding 0.5° predicts one. The same rounding rule at −0.5 h predicts zero. This is a fitted diagnostic. Do not apply it as an archive-wide correction. Outlier 0K962G (July 15 00Z) fits a two-day shift instead. 0K9CQV still misses badly. No observations have been silently moved or removed.

One cross-check uses the contemporary report directly. Page 80 puts the carrier at 00°56′N 175°47′E in the morning of July 17, the same as Jacobson #208. Rounding to whole degrees and adding 0.5° predicts 1.5°N 176.5°E, the position in 0K9A2O **dated July 16, 20Z**. Likewise page 70 puts it at noon on July 16 near 04°N 177°E, consistent with the grid position of 0K98AW dated July 16 00Z after accounting for 11 h 30 west and the apparent date shift. That weather report is a poor candidate for a second ship.

### Did the steamer leave a separate report?

Take the full July 15–17 UTC core records excluding deck 281. None is closer than **607.3 NM** to the stated contact. In the morning flight window 07:00–10:42 ship time (18:30–22:12 GMT), even allowing 50 NM total spatial slack, the lowest lower bound on speed from or to any of those records is **18.77 kt**. For each report subtract 50 NM from its contact distance and divide by the longest time interval available, giving undated hours the whole day. The two lowest bounds involve the same ID US141238 with two different positions at the same hour. The next is 24.77 kt. This is a conditional negative result for three dates in one collection. Date errors, higher speeds and missing observations remain possible.

### Independent checks of Cobalt R15 and Vermilion R21

I found 37 reports under 379140/379141. The 10.18 kt median for adjacent intervals up to 18 h uses core positions. The finer degrees and minutes in the supplementary strings give 10.44 kt, with first and last entries at 34°56′S 174°50′E and 40°27′S 174°05′E. The voyage is consistent with the suggested itinerary. A ship name and exact departure remain unverified here.

The raw July 8 12Z entry 0K8RIA falls within 300 NM of Howland. Same-ID neighbours one day before and after imply two legs at about 94 kt, and its sea temperature reads 12.4°C. Exclude just this one record by its track discontinuity, independently of R15's temperature cut, and the next closest July 2–9 report is 320.8 NM from R15's Howland proxy. No other report approaches either island within 300 NM in that interval. I also recover all 29 Navy records in R15's wider box. I used my own parser and distance calculations throughout.

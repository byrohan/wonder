# Results at sign-off

The primary finding is the [22-second overlap in 2012](TWO-ZODIACS.md). A follow-up JPL calculation completed the same 675–2049 search with **Uranus, Neptune and Pluto added**. Across 120 possible triples, it found 42 candidate intervals. Every one contained a guaranteed overlap under the same motion bounds. The two events bracketing the long gap kept **the same dates, bodies and times** as in the seven-body study. Expanding the body set increased the other events from 10 to 40. [Ten-body JPL intervals](reference/ten-body-jpl.json)

Reproduce from the pinned JPL environment described in the README:

```sh
.venv/bin/python ten_body_check.py gap-work --model jpl --download
```

## Full Moshier baseline

The seven-body Moshier model completed all **2,000 years** from 100 through 2099 on the five-minute grid. Of **6,183,093** qualifying triple-times at the 6° tolerance, **802,550** spanned elements in the tropical zodiac, or **12.980%**. Among the 18 disjoint control centuries beginning in 100 through 1800 CE, rates ranged from **9.30%** (1800–1899) to **16.75%** (500–599). The 2000–2099 result, **9.18%**, was below all 18. This ranking uses those century boundaries and preserves the extra weight of longer episodes. [All century counts](reference/moshier-long-census.json)

```sh
.venv/bin/python catalog.py catalog 100 2100 --engine moshier
.venv/bin/python moshier_summary.py catalog
```

## Remaining checks

The site reported the allocation exhausted and the remaining long scans were stopped. The independent historical JPL five-minute catalog completed years 100–932. Eight full historical centuries through 899 received both-model cadence comparisons. The modern JPL comparison for 1900–2099 is complete. To finish the intervening historical JPL series, follow [the historical reproduction commands](HISTORY.md); existing complete year files are reusable.

The 2100–2699 future five-minute control completed JPL years 2100–2203 and Moshier years 2100–2320. The full future comparison remains open. To reproduce or finish it, download the official [DE441 part 2 kernel](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de441_part-2.bsp) and run:

```sh
.venv/bin/python catalog.py catalog 2100 2700 --engine de441p2 --kernel de441_part-2.bsp
.venv/bin/python catalog.py catalog 2100 2700 --engine moshier
.venv/bin/python future_grids.py catalog --engine de441p2
.venv/bin/python future_grids.py catalog --engine moshier
```

The ten-body Moshier run reached 2038. A separate 5.99°/6.01° sensitivity run failed while serializing its final summary. The integer conversion is corrected in `orb_sensitivity.py`; its endpoint results still need a new run. The two-millennium half-degree search with hour-based JPL screening found 37 sampled episodes. Its planned cross-check against the full five-minute JPL catalog remains open. Independent reruns by a different challenge participant remain welcome.

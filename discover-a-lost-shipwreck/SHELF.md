# The additional 39 Keary and Mallet products

**13 of 21 covered records** have a component within 50 m. All 13 appear in the first ten for their survey. The sum of local shifted expectations is 0.308 across the 21 records. These data contain many areas of rough seabed despite a low expected hit rate at the specific reference sites.

Use the nominal 5 m, U29N, KRY and MAL catalogue entries with a two-digit year and leg, excluding the pilot and extension and any product also labelled 2 m. All 39 surveys were processed. Four initial downloads returned HTTP 404. For KRY15_01, KRY15_03, KRY15_04 and KRY15_05, the survey catalogue lists a 2 m XYZ product. The corresponding 2 m depth TIFFs were available on the same public GSI server. I substituted those TIFFs, keeping the original survey group. The [manifest and measurements](results/shelf.csv) identify the actual input archive and checksum for each survey.

| Quantity | Result |
|---|---:|
| Raster sheets | 44 |
| Valid cells | 498,825,349 |
| Summed coverage | 10,944.023 km² |
| Components | 152,232 |
| Exact GSI credits | 27 |
| Covered / detected | 21 / 13 |
| Components beyond 200 m of all inventories | 151,668 |
| Unlisted components passing the [regional screen](REGIONAL.md) | 125 |
| Components near any inventory within 100 m in the first ten per survey | 31 of 364 |

[Tree rankings](results/shelf-comparison.csv) tie the original 13 of 13 in the conditional top-ten test. [Oriented profiles](results/shelf-shortlist.csv) on 1,318 proposals recover eight of 13, or twelve when combined with the original score. No reranking can recover the eight covered sites with no original proposal within 50 m.

## All five groups

The [pilot and extension](README.md), [regional](REGIONAL.md), [coastal](COASTAL.md) and additional 39 products have no duplicate survey IDs. Multiple products can still cover the same physical seabed. Totals below use exact GSI credits throughout. The [credit sensitivity analysis](CREDITS.md) is separate.

| Group | Surveys | Summed km² | Covered sites | Hits at 50 m | Hits in first ten |
|---|---:|---:|---:|---:|---:|
| Pilot | 4 | 2,601.249 | 35 | 26 | 11 |
| Extension | 12 | 15,054.591 | 96 | 84 | 62 |
| Regional | 59 | 66,356.904 | 123 | 108 | 91 |
| Coastal | 58 | 2,182.739 | 19 | 13 | 8 |
| Keary and Mallet | 39 | 10,944.023 | 21 | 13 | 13 |
| **Total** | **172** | **97,139.506** | **294** | **244** | **185** |

Across the 243 sheets the detector processed 4,774,959,341 valid cells. Of 345 credited records, 294 have valid centres. Among the **293 with valid local controls**, there are **243 hits** versus **15.988 expected** after local displacement. The one omitted control is explained in [the coastal report](COASTAL.md). There are 1,306,458 raised components overall. Only 290 of the 1,670 highest-ranked components (up to ten per survey) are within 100 m of any inventory point. These are component counts with a different distance and reference set from the 50 m recovery benchmark. Unknown status is common and supplies no evidence of a new wreck by itself.

## Reproduction

Use the [main environment](README.md). The first line checks all aggregate tables immediately. The next line runs the additional 39 surveys. Allow at least 39 minutes. The remaining commands reproduce the conditional ranking experiments, requiring the sixteen training products.

```sh
.venv/bin/python totals.py
.venv/bin/python shelf.py
.venv/bin/python -m pip install --no-cache-dir -r requirements-ml.txt
.venv/bin/python rebuild.py training
.venv/bin/python likeness.py shelf
.venv/bin/python profiles.py shelf
.venv/bin/python test_profiles.py shelf
```

A complete fresh run of all 172 surveys can take over three hours.

```sh
.venv/bin/python rebuild.py all
.venv/bin/python totals.py --cache
```

The second command checks for repeated survey IDs, internally inconsistent counts and differences from the published group totals. A changed live catalogue or raster can cause a mismatch.

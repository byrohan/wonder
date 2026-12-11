# Extending the blind scan to 59 survey legs

The original detector recovered a feature within 50 m at **108 of 123** covered wreck records. The top ten features per survey retained **91** of those records. There is still substantial noise. A shape and relief filter yields 284 unmatched components for review, many in clusters of natural relief. None of these counts is a count of newly discovered ships.

## Selection and measurement

From the same GSI download catalogue, take survey identifiers beginning with CE, CV or TC followed by two digits, an underscore and two digits. Require the depth archive name to contain `_5m_` and `U29N`. Exclude the [pilot and extension](README.md). This selected 59 legs, all processed, covering 100 raster sheets. The naming rule is a product filter. A multi-sheet archive can also contain other resolutions or projections. The program uses actual pixel spacing, accepts projected sheets with spacing above 1 m and below 11 m, and transforms detections to UTM 29N.

| Measure | Rerun result |
|---|---:|
| Cells with depth between 0.2 and 500 m | 2,514,725,151 |
| Summed sheet area | 66,356.90 km² |
| Detected components | 660,548 |
| GSI records credited to these surveys | 149 |
| Valid depth at reported centre | 123 |
| At least one component within 50 m | 108 |
| Expected from local shifts, rounded per leg | 1.502 |
| Recovered in the top ten per leg | 91 |
| Top-ranked components within 100 m of any inventory | 143 of 585 |
| Components over 200 m from all three inventories | 658,866 |
| Unmatched components passing the review filter | 284 |

Areas include overlaps both within and between surveys. They cannot be treated as the geographic extent of unique seafloor. A detector match can be incidental. A survey without enough proposals contributes fewer than ten to the ranking denominator.

## Controls and review

The [original search](scan.py) sees only grid data. As in the pilot, the [comparison](benchmark.py) uses 512 seeded controls per wreck, uniform in area from 300 to 1,300 m from its reported location, conditioning on valid cells. Every covered target has valid control draws. The expected total adds the per-leg estimates rounded to three decimals. A local comparison does not correct for search effort, targeted resurveying or the dependence of the catalogue on some of the same data.

For the review filter, require more than 200 m separation from GSI, NMS and UKHO, local valid fraction ≥0.9, peak high-pass relief ≥2 m, length ≥20 m, aspect ratio ≥1.6, depth ≥10 m and original score ≥10. The 284 components are concentrated in just 23 legs. Three of those legs account for 140. Adjacent peaks may describe a single ridge. Even an isolated top-ranked return can be a poor wreck candidate, as the [2 m comparison](FINEGRID.md) shows. The operational purpose of this filter is to reduce manual review. Its thresholds are exploratory.

## Reproduce

Use a fresh private cache in the [README environment](README.md). This step downloaded 8.19 GB of survey ZIPs in total over about an hour. Large fetches are serial, spaced by at least one minute. The script removes only the survey ZIP it just fetched after processing and keeps local intermediate tables and small raster windows. A previously present archive is retained. Avoid `--keep` under a tight space budget. Rerunning skips legs with an existing summary. Check for a final message reporting 59 processed and compare to [regional.csv](results/regional.csv), which includes original source names and hashes. Missing or modified online products can change totals.

```sh
.venv/bin/python regional.py
.venv/bin/python regional.py --summary
```

For a smaller reproduction, supply individual survey identifiers, for example `.venv/bin/python regional.py CE20_01 CV21_03`. Inputs are [INFOMAR](https://www.infomar.ie/data) products, the GSI shipwreck inventory, the NMS viewer point layer and the UKHO public wreck database. See the [main report](README.md) for sources and attribution.

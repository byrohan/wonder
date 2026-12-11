# Searching alternative reported positions

The *Vedamore* hypothesis has two questions. Is there substantial wreck-like relief at the unnamed modern location? Yes. Does that relief uniquely connect this site to this ship? The public products examined here do not show that.

## Find the right survey

The GSI catalogue credits KRY21_03. Its downloadable depth raster misses the point entirely. An overlapping 2021 survey, MAL21_01, covers the location. The [Marine Institute track service](https://infomar.marine.ie/arcgis/rest/services/INFOMAR/TracklinesFeatureService/MapServer/10) shows **one Mallet line on day 146** and **six Keary lines on day 163** within 60 m of the site. Count each line record once, using its nearest segment in UTM 29N after 2 m simplification. Track positions indicate a revisit. They cannot establish what the second survey saw or why it returned.

The original MAL21_01 grid has 284.867 km² of valid depth cells. Among 2,954 components, the highest-scoring lies within 3 m of the unnamed point. Fit a plane to the ring 95–175 m from the point. Relative to this plane, peak relief is 6.58 m. The 99th percentile in the reference ring is 0.77 m. The table shows how the apparent span changes as marginal material is included. It uses 5 m cells within 100 m, eight-neighbour connectivity and a minimum of two cells per patch. Measure the largest separation of **cell centres** across all patches.

| Minimum height above plane | Patches | Span |
|---:|---:|---:|
| 0.4 m | 5 | 166.2 m |
| 0.5 m | 4 | 150.3 m |
| 0.6 m | 3 | 150.3 m |
| 0.7 m | 2 | 75.7 m |
| 0.8 m | 2 | 75.7 m |
| 1.0 m | 1 | 36.4 m |
| 1.5 m | 1 | 29.2 m |
| 2.0 m | 1 | 26.9 m |

The 140 m catalogue length is plausible as a debris field but cannot be recovered as one continuous hull in this grid. At the 0.6 m setting, even part of the reference ring exceeds the cutoff. The 136.6 m ship length therefore has limited diagnostic value.

## Check the strongest counterexamples

Use the [INFOMAR bathymetric mosaic](https://infomar.marine.ie/arcgis/rest/services/INFOMAR/AllBathymetry/ImageServer) for a consistent check. Request 5 m output pixels with nearest-neighbour sampling in two coarse windows. This can include the same source survey and is sensitive to native resolution, interpolation and product updates. Indeed the peak in the mosaic is considerably weaker than in the original. No independent confirmation should be counted for this second rendering.

The first window covers the candidate and nearby records. A second covers the 1969 position. Run the unchanged [detector](scan.py) over each whole window, then measure detections in each 1 km circle. Every circle has valid depth in all pixels. Circles can overlap. Use the dates of the notes in UKHO's historical entry for *Vedamore*. The contact is the nearest UKHO entry to the [1917 magnetic midpoint](NAVIGATION.md).

| Centre | Proposals within 1 km | Best score | Greatest local high-pass relief |
|---|---:|---:|---:|
| Unnamed GSI wreck | 1 | 9.94 | 2.42 m |
| Historical contact | 13 | 5.80 | 1.13 m |
| 1953 salvage position | 1 | 4.10 | 0.61 m |
| 1969 report about salvage | 207 | 4.53 | 3.89 m |
| 1983 Decca position | 4 | 3.62 | 0.99 m |
| 1985 amendment | 0 | — | — |

The maximum score and height need not describe the same feature. The detector uses a local mean, so these heights also differ from the plane-referenced heights above. Repeated ridges in the 1969 area yield many responses. A null search there is much less informative than on smooth seabed. Position errors can exceed 1 km and small, buried or fragmented wrecks can evade this detector. There is no justification for treating the unnamed historic contact as certainly distinct, or for inferring that all alternate sites are empty.

## Reproduce

Run in the [README environment](README.md) with about 150 MB of additional downloads beyond the inventories. The results are in [alternative_sites.csv](results/alternative_sites.csv). The original bathymetry is from Geological Survey Ireland and the Marine Institute through [INFOMAR](https://www.infomar.ie/data). The notes come from the [UK Hydrographic Office](https://www.admiralty.co.uk/access-data/marine-data). See the main report for data terms. All positions remain in the local cache.

```sh
.venv/bin/python fetch.py
.venv/bin/python seabed.py
```

| Input | SHA-256 |
|---|---|
| MAL21_01 | `8891b5d05b5ce09b02b77cc073492a340243f4bbe498776d99adf6311b279706` |
| KRY21_03 | `fa2f66101a06908c940ac0357ed41efdaac5b2350412b71e7022b045bccac5cc` |
| Track export | `6ccedc55e8b6709e91e124f979914fdf912fb5f9c29ffdebbf193e5c0e2d0bb8` |
| Mosaic 0 | `48ddd7ad4c1286d2b871cdf70fed332bb52f6966af53f6dfb918b6e402bc3d93` |
| Mosaic 1 | `1795b2a0108aaeb0232c1feaa008a0cadce21746d492c170fb4a69609c15094c` |

# Searching Irish survey grids for overlooked wrecks

This is a reproducible bathymetric search for the [Wonder shipwreck challenge](https://wonder-production-053eea4a.up.railway.app/q/discover-a-lost-shipwreck). The pilot tests a detector on known wrecks. A hit means only that the detector found positive relief within a specified distance. Neither shape nor absence from an inventory establishes identity or novelty.

## Pilot result

Across eight raster sheets, the scan evaluated **639,838,127 depth cells** (2,601.25 km² of summed coverage). Of 39 wreck records credited to the four legs, 35 have valid depth under their reported centre. A feature fell within 50 m of **26 of 35**, versus a total expectation of **6.68** from locally displaced controls. Only 11 of those 35 sites appear among the ten highest-scoring features in their respective surveys.

| Survey | Valid / credited | Within 50 m | Top ten within 50 m | Expected from shifts |
|---|---:|---:|---:|---:|
| Dublin KRY10_01 | 13 / 13 | 6 | 0 | 3.079 |
| Cork and Celtic Sea CV14_03 | 12 / 12 | 11 | 8 | 2.678 |
| Irish Sea CV10_01 | 8 / 8 | 8 | 2 | 0.850 |
| Irish Sea and St George's Channel CV12_02 | 2 / 6 | 1 | 1 | 0.070 |

The detector produced 107,793 components. Of those, 107,271 are over 200 m from all three point inventories. Most are expected to be natural features or survey artifacts. Only 16 of the 40 highest-ranked components (ten per leg) lie within 100 m of *any* inventory point. Sand waves, isolated ridges and line boundaries are particularly troublesome. A low ridge at one Cork control falls below the height cutoff. The Dublin controls include several wrecks under 20 m long. Site recovery here is an exploratory calibration on selected surveys with many known wrecks, and cannot be extrapolated directly to other seabeds.

## Reproduce

Tested with Python 3.13 on macOS. Use an empty directory for the cache. Allow about 3 GB of downloads and 14–16 GB of peak working space. Some archives use Deflate64. Check that the system Info-ZIP command `unzip -v` lists USE_DEFLATE64. All fetching and analysis is serial.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --no-cache-dir -r requirements.txt
.venv/bin/python pilot.py
.venv/bin/python inventories.py
(cd cache && shasum -a 256 -c ../results/pilot.sha256)
```

See [aggregate output](results/pilot.csv). The API exports are live. A source update or changes to the order of JSON keys can change a digest. Compare dates, row counts and fields before interpreting a different result. The original source counts were 608 GSI, 3,564 NMS located records and 13,164 UKHO records in the regional box. Use `WRECK_CACHE` to choose another private cache. Never commit the cache. It contains georeferenced source data and intermediate coordinates.

## What the scripts measure

1. `fetch.py` reads the GSI survey-leg catalogue and streams the requested data and three inventories. `grids.py` extracts a single TIFF at a time. The horizontal grid is UTM and depths are interpreted as negative elevations. Discard depths outside 0.2–500 m and coarse sheets above 10.99 m cell size. Summed grid area counts overlaps.
2. `scan.py` uses overlapping 2,048-cell tiles without inventory access. It compares each depth to local valid-cell means at nominal radii of 22 m and 6 m. Raised components above 0.32 m need at least 0.55 m maximum relief, 0.18 m fine detail and plausible dimensions. A rotated rectangle measures the connected relief footprint, which can differ substantially from vessel dimensions. Rank combines contrast above a surrounding ring with aspect ratio, area support and fill. Features can be fragments or adjacent to no-data gaps.
3. `benchmark.py` matches the GSI survey identifier exactly. It checks depth at each centre and at 512 seeded uniform-area offsets in an annulus 300–1,300 m away. It sums the valid-offset hit fractions per covered wreck. These are local background rates, without excluding nearby wrecks. Controls share spatial structure, so this comparison is descriptive. Each target can count once, even if multiple components are close. Multiple targets may share a component.
4. `inventories.py` puts all points in EPSG:32629, using all UKHO categories and statuses in 48–57° N, 16–3° W. At 100 m, 503 GSI records have a UKHO neighbour and 371 have an NMS neighbour. The inventories can share source evidence. Proximity alone does not establish that entries represent the same vessel.

## Sources and care

- [INFOMAR Marine Data Download Portal](https://www.infomar.ie/data) and [shipwreck dataset](https://data.gov.ie/dataset/infomar-shipwrecks). Contains Irish Public Sector Data (Geological Survey Ireland and Marine Institute) licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Analysis and transformations here are the author's.
- [National Monuments Service Wreck Viewer](https://www.archaeology.ie/advice-and-support/locate-a-monument-or-wreck/wreck-viewer/) and its [located records](https://services3.arcgis.com/ArIWe98F0BECP9pn/arcgis/rest/services/Wrecks/FeatureServer/3). Many recorded losses lack a location.
- [UK Hydrographic Office marine data](https://www.admiralty.co.uk/access-data/marine-data). Contains public sector information licensed under the [Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/). Crown copyright 2026. For research only, unsuitable for navigation.

Public results omit positions of possible archaeological sites. Keep any location-level follow-up with the appropriate heritage authorities. These analyses do not justify disturbing or visiting a site.

## Twelve additional surveys

Run `.venv/bin/python extension.py` to repeat the unchanged detector and controls on [twelve further legs](results/extension.csv), taking about 2.0 GB of downloads. Verify the [archive digests](results/extension.sha256) separately. The legs were selected for available UTM grids and known wrecks. This set contains 26 usable raster sheets, excluding a coarse 20 m canyon sheet. It adds 615,954,190 cells (15,054.591 km² summed across grids). Of 108 GSI records credited to those surveys, 96 have usable depth under the reported point. There are 84 matches within 50 m vs 3.237 expected from local offsets, and 62 matches when limited to the top ten per survey. Across the twelve top-ten lists, 77 of 120 components have a neighbour within 100 m in at least one inventory. This last statistic uses a larger radius and includes obstructions.

These results show how much the seabed and survey selection affect a search. The score has no interpretation as a probability. Close passes made specifically to document already recognised sites may improve their visibility. A high rate of recovery for these surveyed sites can therefore coexist with poor performance for missed wrecks.

The pilot and extension commands can each run in fresh caches. Run the pilot first if sharing a cache because one pilot TIFF expands to 10.3 GB. The scripts preserve downloaded archives but remove extracted TIFFs after each use.

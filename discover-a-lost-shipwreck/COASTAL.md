# 58 finer coastal survey products

The 2 m coastal group is a harder setting for the [original detector](README.md). Of 22 GSI wrecks with an exact survey credit, 19 have valid centre pixels. **13 of 19** have a proposal within 50 m. Eight are among the top ten of their respective surveys.

One of the 13 hits has **no valid displaced control** in 512 draws on its survey. Excluding that record gives a like-for-like comparison of **12 of 18** against **4.264 expected** from the local shifts. The missing control is in KRY24_01. Nearby geology, data gaps, intensity of surveying and incomplete inventories limit interpretation.

| Quantity | Count |
|---|---:|
| Survey products / individual sheets | 58 / 65 |
| Valid grid cells processed | 505,616,524 |
| Summed raster coverage | 2,182.739 km² |
| Raised components | 285,505 |
| More than 200 m from all three inventories | 282,347 |
| Passing the [regional](REGIONAL.md) screen | 267 |
| Selected automatically, up to ten per survey | 561 |
| Of those, within 100 m of any inventory point | 23 |

Many components are adjacent parts of a single natural feature. Counts are not unique sites. The area includes overlap.

## Alternative rankings

[Tree votes](results/coastal-comparison.csv) increase top-ten recoveries from 8 to 10 among 13 records with an available proposal. No previously recovered record was lost. The central 95% of the paired survey resampling spans zero to +45.45 percentage points. This is a small group with two gains. The larger [regional test](RANKING.md) showed no benefit.

[Relief profiles](results/coastal-shortlist.csv) on 2,241 proposals from 57 nonempty legs retain just one of ten reachable targets, compared with eight for the original score and four for the combined score. This compares the first ten within a fixed shortlist of up to 40.

## Selection and a grid correction

Use KRY and GEO survey IDs with a two-digit year and leg number, a nominal 2 m U29N link, no 5 m designation and no pilot/extension overlap. A name in the catalogue only describes the advertised resolution. The Dublin archive KRY09_02 is named U29N but its TIFF stores WGS84 geographic cells of about 0.0000262 degrees. The original metric grid check correctly rejected it. For this one archive, reproject the horizontal grid to EPSG:32629 at 2 m with nearest-neighbour sampling, preserving negative depth and the no-data mask. Its 15,266,121 valid output cells are resampled values. The leg has no exact GSI credit.

See [per-survey metrics and source hashes](results/coastal.csv). The [source terms and setup](README.md) apply. Allow an hour or more with an empty cache. The first command below is sufficient for the detector benchmark. The remaining commands add training surveys and alternative ranking tests, with the large training sheet processed in a separate step.

```sh
.venv/bin/python coastwise.py
.venv/bin/python -m pip install --no-cache-dir -r requirements-ml.txt
.venv/bin/python rebuild.py training
.venv/bin/python likeness.py coastal
.venv/bin/python profiles.py coastal
.venv/bin/python test_profiles.py coastal
```

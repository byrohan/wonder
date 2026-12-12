# Do the March 23 object ratings locate a source?

![Image-matched comparison of conditional transport scores](results/conditional.png)

**In this experiment most of the spatial difference comes from the weights assigned to four images.** At a 50 km smoothing width the closest-scoring origin is the same for the twelve class-5 points and for an image-matched control in **each of ten** transport cases, after pooling five repeats per case. This is a test of the incremental information in the *positions within each image*. The controls cannot resolve whether the counts across images themselves contain an aircraft signal.

## A comparison that keeps the camera locations fixed

[Geoscience Australia's tables](https://d28rz98at9flks.cloudfront.net/111041/Rec2017_013.pdf) list 70 objects in four Pléiades images. Our [pair audit](SATELLITE.md) found that one 251 m group accounts for all six close pairs among the 12 highest-rated objects. I tested whether the positions of those twelve change where a simple forward model puts the source.

1. Move hypothetical items from a fixed corridor on the seventh arc to the image time. For each grid point, average a kernel exp(−d²/(2h²)) across simulated endpoints. Here d is the endpoint distance to one detection in a local azimuthal equidistant projection centred at 35°S, 91°E. h takes 20, 50 and 100 km for sensitivity. These widths were not estimated from a recovery.
2. Average over the twelve high-rated points. This asks about **one** hypothetical item. Multiplying twelve likelihoods could imply independence we do not have. Normalize the scores over 775 grid points so that each complete profile sums to one. The reference examples are outside this normalization.
3. Replace each point by the average over every detection in the same image. The four weights stay at 1/12, 0, 2/12 and 9/12. This holds the counts and the detected backgrounds fixed. It does not reconstruct footprints, cloud cover, size-specific detection, missing detections or a natural-debris model. In particular, treated points also enter the matched control.
4. Compare the profiles with total variation (TV), half the sum of absolute differences. Zero means identical and one means disjoint. The TV is a description of two normalized score shapes. It says nothing about the probability any item is from the aircraft.

| Change to the 12-point profile | TV at 50 km | Peak shift |
|---|---:|---:|
| Retain image counts, average within images | 0.01307 | 0 km |
| Give all 70 detections equal weight | 0.13239 | 10 km |
| Give each image ¼, average within images | 0.24862 | 38 km |
| Exclude image 4, keep the three remaining top points | 0.36680 | 55 km |

The table uses equal raw weights for eight surface scenarios before normalization. None is assigned a physical probability. Counting the quartet once and rematching changes the first TV to **0.00351**. Dropping it and rematching gives 0.00334. Between pairs of the eight surface scenarios the median TV on the top points is **0.221** (range 0.069–0.324). Changing the current product or the assumed floating behaviour can matter much more than swapping positions within each image.

At 20/50/100 km the pooled matched TV values are 0.02943/0.01307/0.00570. The paired 50 km contrast ranges from 0.01303 to 0.01313 over five seeds. The median *unpaired* TV of top profiles across seeds is 0.01104. Common noise matters when comparing small differences. At 100 km the two peaks are one ~10 km grid step apart. The peak near 35.23°S, 92.25°E at 50 km is **conditional on the imaged region, item assumptions and corridor**. It is unsuitable as a wreckage fix.

The [shuffle reference](results/shuffle.csv) randomly reassigns 12 top labels within scenes 20,000 times per width. At 50 km 9.1% of relabellings have at least the observed TV (plus-one convention). The 20 km and 100 km figures are 3.2% and 21.7%. Proximity itself entered the ratings, and we tried several widths. These tails do not measure significance for an MH370 origin.

## Physical inputs and model checks

* [CSIRO Part III](https://www.atsb.gov.au/sites/default/files/2024-02/mh370_csiro-ocean-drift-iiil.pdf) motivates a 04:00 UTC approximation on March 23, the 0%, 1.2% and 3% wind cases and a 5 NM/day dispersion scale. We use a different ocean model, separate wave case, Gaussian increments and a conditional control for image choice. No claim of a CSIRO replication.
* From March 8 at 00:19:30 UTC, move particles for 15 days and 3 h 40 min 30 s. The [reference arc](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874) by Frederik Lilani (CC BY 4.0) supplies the fixed reference trace. Sample its 31–40°S portion every 10 km. At each point take perpendicular offsets −25, −12.5, 0, 12.5, 25 NM. The ends of the grid sample only a subset of possible sources. Four R4 comparison sites and the CSIRO illustration at 35.6°S 92.8°E are scored separately, without using them to choose the peak.
* Contains modified E.U. Copernicus Marine Service information. [GlobCurrent](https://data.marine.copernicus.eu/product/MULTIOBS_GLO_PHY_MYNRT_015_003/description) at ¼° and [GLORYS12](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description) at 1/12° supply daily currents at the shallowest and closest-to-15 m levels. Compare shallow alone, shallow plus either wind coefficient, shallow plus [surface Stokes drift](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_WAV_001_032/description), and deeper currents alone. [10 m stress-equivalent wind](https://data.marine.copernicus.eu/product/WIND_GLO_PHY_L4_MY_012_006/description) and waves are sampled every six hours. Currents include wind-driven components and these additions can double count part of the motion. The cases are sensitivity tests.
* Interpolate linearly in space and time, take 3 h midpoint steps on WGS84 and add independent zero-mean increments with horizontal RMS 9.26 km after one day. Reuse the same draws across model cases. Use 1,024 draws per launch, ten cases, 780 launches, five independent seed sets, **39,936,000 trajectories**. Failed paths in the grid experiment would abort the run.
* [Deterministic integration checks](results/integration.csv) compare 1 h steps (largest case-wise 95th percentile change 0.31 km) and interpreting daily means at 00 instead of 12 UTC (median changes 4.1–7.9 km, 95th percentile up to 39.4 km). Some individual paths change much more. A small integration error cannot guarantee good current fields or item physics.

## Reproduce

Use Python 3.13 in this directory. The quick check below downloads just the public PDF and recomputes the weights from the [775 × 70 matrix of average encounter scores](results/mean_scores50.csv). Column names refer to GA table and point. Rows follow the 50 km rows of [profiles.csv](results/profiles.csv). This audits the comparison only.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r drift-requirements.txt
.venv/bin/python -m unittest test_transport test_clustering
.venv/bin/python plot_selection.py
```

Full run from a clean checkout, including cached data fetch, score matrix and chart:

```sh
.venv/bin/python run_transport.py images
```

Allow substantial network transfer and time. The public versioned ARCO Zarr stores contain global chunks. Each reader crops and caches only regional fields, spacing requests. [Cropped array hashes](results/transport_inputs.csv) identify our inputs. A removed archive version or changed hash needs investigation. Use a clean data directory for changed inputs or code, as particle and kernel caches are keyed by model, count and seed. [All contrasts](results/robustness.csv) and [between-model differences](results/model_pairs.csv) pool five repeats. Files beginning with selection and source_profiles show **only the first seed** for half-sample checks and the separate benchmarks. In particular, an extremely small encounter score is compatible with an unrelated image object. It cannot exclude a search site.

## Can the model predict observed tracks?

I matched six-hour quality-controlled positions from [NOAA/AOML's Global Drifter Program](https://erddap.aoml.noaa.gov/gdp/erddap/info/drifter_6hour_qc/index.html). The source query in `drifters.py` returned 12,851 positions for 68 instruments between 28 February and 1 May 2014 (CSV SHA-256 `3088d702d4cfe7bfeca35a6c4cc82fb09ee54b82365bb64c1249bd1f92b5e129`). The site can revise its historical data.

Select 00 UTC positions within 20–45°S, 79–116°E on March 8, March 25 and April 10 with another observation in the outer query region 15 days later. Require unchanged drogue status as defined in the source metadata. A drogue is the submerged anchor that helps a buoy follow currents at depth. This yields 57 windows on 26 instruments. Three out of 1,140 paths have missing model data, all in 3% wind cases with a drogue. [Individual errors](results/validation_tracks.csv) retain these rows. [Date-specific summaries](results/validation.csv) exclude only missing predictions in each case. The [paired comparison](results/buoy_score.csv) uses complete windows across all ten cases separately in each direction.

**March 8.** Of 20 starts, 7 devices had lost their drogues and 13 retained them. The nearest start to 35.6°S, 92.8°E was 598 km away. Among the seven undrogued buoys the lowest median 15-day miss across the eight surface scenarios was 82.85 km (GLORYS with Stokes drift) versus 183.63 km at rest. This is the best in the comparison after seeing the data. It provides no local calibration of the source peak.

**Across dates.** Average the forward endpoint errors within each ID before taking the mean over IDs. The 19 undrogued windows represent nine devices. The lowest surface-case mean miss is **132.75 km**, against 178.21 km without moving. Only three of its 19 windows are within 50 km. Resampling IDs 10,000 times gives a 2.5–97.5 percentile range of −29 to +124 km for the improvement. Every tested surface case has a range spanning zero here. By comparison, the 15 m GlobCurrent case improves on staying put for 15 of 17 drogued IDs (mean miss 113.50 km vs 196.47 km over 36 complete windows). These resampling intervals are descriptive. Buoys may share flows, drifters may already inform the underlying products, and a buoy without its drogue is an imperfect debris proxy. No parameters were fitted. The reverse integrations simply test deterministic reversibility against observed starts.

To audit the paired summary from saved error rows run `.venv/bin/python buoy_score.py`. For a gridded-data rebuild run `.venv/bin/python run_transport.py drifters` after installing the same dependencies as above. This extends the gridded cache to all 63 days. [Input hashes](results/validation_inputs.csv).

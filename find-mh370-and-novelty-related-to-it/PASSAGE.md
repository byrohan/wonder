# Season shifts and a recovery at Réunion

**A flaperon-like drift check favours the northern start over the southern one under the 15 m reference. The same test is weak at locating a source on the arc.** My initial use of unadjusted surface velocities reversed the comparison. A separate fit to drogued observations largely reconciles the two depths. Both the reversals and the controls matter.

![2014 release profiles and north minus south contrasts](results/passage.png)

## Main comparison

Fractions of all starts with **first entry within 200 km of central Réunion on days 400–508**, including trajectories that end after an entry. Two fixed R4 checks use 33.87390°S 94.45410°E and 37.94154°S 87.82790°E. There are 16,384 trials per cell. The ranking measures only conditional transport under each model.

| Current reference | Rotation left | Northern | Southern | N − S (points) | Simulation SE (points) |
|---|---:|---:|---:|---:|---:|
| 15 m | 10° | 8.73% | 1.55% | +7.18 | 0.24 |
| 15 m | 20° | 4.14% | 2.08% | +2.06 | 0.21 |
| Surface | 10° | 9.60% | 13.09% | −3.49 | 0.29 |
| Surface | 20° | 4.62% | 7.30% | −2.68 | 0.26 |
| 15 m adjusted | 10° | 8.60% | 2.20% | +6.40 | 0.25 |
| 15 m adjusted | 20° | 4.82% | 2.64% | +2.17 | 0.21 |
| Surface adjusted | 10° | 8.60% | 2.49% | +6.11 | 0.29 |
| Surface adjusted | 20° | 4.38% | 2.84% | +1.54 | 0.15 |

Standard errors use 16 independent batch differences and measure random simulation noise only. They omit errors in currents, wind, the flaperon response and recovery assumptions. The 15 m reference is closer to the experimental drogue benchmark. Applying the full added drift to surface currents is a deliberate sensitivity case. The reference adjustment below tests that distinction after seeing the reversal.

* **Weak localisation.** The two unadjusted 15 m maxima occur at 34.75°S and 33.25°S. Of 49 strips, 25 and 42 reach at least half the maximum. At the respective peaks the 2014 fractions are 10.41% and 4.46%, below means of **11.39% and 5.39%** in the four shifted years. Only one strip outperforms all four years at 10°, none at 20°. Even maxima chosen using 2014 are not especially strong against season controls. The four adjusted maxima vary from 31.50°S to 35.00°S. None identifies an individual sonar gap.
* **Timing and scale.** All four adjusted comparisons keep the northern sign for first entries with radii of 50, 100 and 300 km, or starting on day 450. Moving to day 478 at 200 km reduces the 20° differences to just +0.29 and +0.15 points. Counting entries at **any** time changes the raw surface comparisons from negative to +4.02 and +0.29. Recovery on a date does not imply first arrival near that date.
* **Numerical controls.** Additional four-batch runs at 15 m vary the time step to 3 hours, shift the current time stamp to midnight, halve or double the random walk, or place the strips on the arc itself. All 10 paired differences in 2014 remain positive, ranging from +1.39 to +7.86 points. The centred-strip run leaves fixed-site launches unchanged, repeating the first four batches there.
* **Attrition.** For example, 9,743 of 16,384 northern paths and 10,901 southern paths in the 10° 15 m case last to day 508. Earlier observations are retained. An exit can prevent a future encounter. Many losses are near masked coastlines, so uniform censoring would be implausible. At 20° the northern path counts for presence from day 400 are 733 by Réunion and 665 by a control 5° farther south. Broad transport can also carry items to nearby latitudes.

## Testing the current reference with drogued buoys

I used an empirical check of the possible double counting of wind. Estimate one linear wind-related difference between each current product and observed motion of buoys with the drogue still attached. This is a change of reference for the added flaperon vector. It cannot measure the leeway of a real aircraft part.

1. Use consecutive 00–00 UTC days with five fixes, a drogue retained beyond the day and a start in 10–45°S, 48–110°E. Compute the WGS84 displacement vector divided by 86,400 s. Trapezoidally average each interpolated current and 10 m wind at the five **observed** positions. Require both current depths valid. Represent east and north components by real and imaginary parts.
2. Fit the complex scalar `c = sum(conj(wind) * (observed − current)) / sum(abs(wind)^2)` by least squares, without intercept. Days receive equal weight. Exclude all 2014–15 observations and all instruments present in the 2014–15 validation set. Fit on 27,522 days from 241 IDs, assess on 19,118 days from 173 other IDs. Common flows and any contribution of drifters to the gridded product limit independence.
3. At the surface the fit subtracts 0.669% of wind speed downwind and 0.225% to the left. Held-out RMS vector error falls from 0.1632 to 0.1481 m/s, improving 160 of 173 instruments. At 15 m the adjustment instead adds 0.122% along and 0.022% to the left. RMS changes from 0.14455 to 0.14468 m/s, slightly worse, with 74 of 173 improved. This favours keeping the original 15 m reference as the simplest primary comparison.
4. Apply the empirical vector at each trajectory step, leaving the separate experimental approximation unchanged. Rerun 2014 for both depths and angles. The reversal disappears for this passage window. This exploratory correction was developed in response to the depth sensitivity. Verification on real buoys tests **daily velocities**. Forecast skill at the 508-day horizon remains unresolved.

[Drifter cross-products](results/drifter_crossproducts.csv) · [Reference fits](results/reference_skill.csv) · [Contrasts](results/passage_contrasts.csv) · [Peak diagnostics](results/passage_peaks.csv) · [Baseline counts](results/passage_base.csv) · [Parameter checks](results/passage_stress.csv) · [Adjusted counts](results/passage_reference.csv)

## Question

The [ATSB](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf) records the recovery of the flaperon on Réunion on 29 July 2015, 508 days after the disappearance. Would a launch area that sends simulated items close to the island near that date be unusually successful with 2014 weather and currents? Or does it do so in most years? The comparison releases the same set of hypothetical items on March 8 in 2012, 2013, 2014, 2015 and 2016. The four displaced years are a small sensitivity set and can share months of forcing. There are no mystery flights in the control years.

**No crash posterior.** A path within a circle is just a near passage. We cannot use this to estimate landing, recovery, reporting, drift before beaching, biofouling, or the aircraft's prior distribution. Recovery day is an upper bound for arrival. A passage before the 400th day is therefore not physically excluded. We report it separately.

## Rebuild

Use a C++17 compiler named c++ and Python 3.13 on a 64-bit system with a POSIX shell. These commands fetch public inputs once and only compile our own local C++ kernel. Allow tens of minutes to hours depending on cores, compiler and network. Do not run two copies of the same stage in the same folder. Use a clean cache after code or input revisions.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r drift-requirements.txt
.venv/bin/python -m unittest test_passage
.venv/bin/python history.py
.venv/bin/python history.py --level 15
.venv/bin/python ncwind.py
.venv/bin/python pack_history.py
.venv/bin/python run_passage.py all --packed --workers 3
```

For an **offline check** after installing the dependencies, run `python annual_skill.py --audit`, `python current_reference.py --audit` and `python season_summary.py --audit --reference`. These recompute summaries from small committed tables. The full recipe integrates 42,598,400 baseline paths, 10,649,600 stress paths and 3,407,872 adjusted paths (56,655,872 total, plus the separate forecast validation). Matched controls reuse draws. The total is a computation count.

For numerical validation, run `.venv/bin/python ocean.py` **before** packing and then `.venv/bin/python check_passage.py`. The [SciPy comparison](results/passage_checks.csv) uses 208 starts per year and four deterministic models. Changing the interpolation code gives differences below 1 mm at 15 days. Using float32 regional crops from the other Zarr layout gives at most 0.014 m. All 63 overlapping daily crops match at float32 precision at both 0 and 15 m when packed. These checks address units and implementation only.

## Forcing

* Contains modified E.U. Copernicus Marine Service information. Use the 202411 [GlobCurrent](https://data.marine.copernicus.eu/product/MULTIOBS_GLO_PHY_MYNRT_015_003/description) release, ¼° daily surface and 15 m horizontal vectors at 12 UTC. The time history spans March 6, 2012 to August 3, 2017 and covers 40–116°E and 54–2°S. No values are inferred across missing corners. The supplied geometry covers all launches and the target. If a trajectory exits the domain or loses current support it stops and keeps any earlier encounter. We report both types of attrition separately. No replacement or survivor reweighting enters the passage fractions.
* NCEP-DOE Reanalysis 2 data provided by the [NOAA Physical Sciences Laboratory, Boulder, Colorado, USA](https://www.psl.noaa.gov/data/gridded/data.ncep.reanalysis2.html). Six-hourly 10 m winds on the Gaussian grid, true latitude axis retained.
* Original grid points were extracted through public, versioned products. SHA-256 of the packed NumPy arrays for this run, including NPY headers:

| Field | SHA-256 |
|---|---|
| 0 m current | `8f22b46b662bcbe46efdf7cb5ef50641262a1634a6b40c6b03966c331bfe8fd6` |
| 15 m current | `60e43fdbd3db9968b06b5e31525972251e6ea98689e1d9949be26d437c64d0b3` |
| 10 m wind | `066ba63597d16404925a47ac0f1b60ceed642dd1768f8420580777e2c5eecc81` |

## Experiment

For each year take 49 equal-count strips centred at 28–40°S every 0.25° on [Lilani's dated reference arc](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874), CC BY 4.0. The arc latitude is uniform within ±0.125° and the perpendicular offset uniform within ±20 NM before the launch. Also run fixed starts at both R4 records checks and the 35.6°S 92.8°E illustration from CSIRO. These extra starts are outside strip summaries. Matched seeds across forcing years and scenarios. Each batch contains 1,024 launches per strip and comparison site. The main experiment uses 16 independent batches.

The integrator uses linear interpolation on three axes, six-hour midpoint updates on WGS84 plus isotropic increments with horizontal RMS 5 NM per day. Each update uses two independent three-hour noise increments to permit refinement with the same draws. Seeded noise helps test sensitivity to unresolved flow. An unconstrained random walk over 508 days is an assumption, with no calibration to a real flaperon.

The leading paired cases use 15 m currents plus a vector at 10° or 20° left of the downwind direction with magnitude 1.2% of the 10 m wind speed plus 0.10 m/s. [CSIRO Part II, section 2.3](https://www.atsb.gov.au/sites/default/files/2024-02/mh370_ocean_driftii_final.pdf) motivates these bracketing trials relative to drogued instruments. We simplify the sea state and leeway physics, and substitute other wind and current fields. Currents alone at each depth, simple 1.2% wind, changing current depth, no rotation and reducing the extra term provide sensitivity cases. In particular adding wind to surface currents could count wind effects twice.

Check distances every six hours using spherical haversine geometry (radius 6,371.0088 km). The reference point 21.12°S 55.53°E approximates the island centre. It is not a beach coordinate. Score first entry and any recorded presence within 50, 100, 200 and 300 km. The main contrast is first entry into the 200 km circle on days 400–508. This is a broad diagnostic window chosen for the exercise, with tighter start dates at days 450 and 478. A 200 km circle also includes other waters and does not distinguish individual islands. Controls at ±5° and ±10° latitude and a 60°E crossing show broader westward transport.

## How much information is there in the right year?

[Score table](results/year_skill.csv) · [508-day attrition sensitivity](results/year_retention.csv) · [Individual forecast scores](results/year_forecasts.csv) · [Input hashes](results/year_inputs.csv)

**The actual year helps predict real buoys over weeks and months. Its benefit after 508 days is much less certain.** The following check is deliberately separate from the flaperon scenarios. Buoys and debris drift differently.

Download the 2012–2017 [NOAA AOML Global Drifter Program](https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.html) quality-controlled 6-hourly positions in the forcing box. For each March 8 at 00 UTC from 2012–16, start at each measured position in 22–44°S, 65–111°E with an observed endpoint in the outer box and no indicated change in drogue status through the horizon. Drop unknown 1970 loss dates. Instruments can repeat. Long-lived buoys remaining in-region are a selected sample. They can also inform the gridded products, so the check may be optimistic.

Use 512 draws per observed start and forcing year. Compare the actual year with the average of the four other years at the same season and duration. The energy score is mean 3D Earth chord distance to the observed endpoint less half the mean pairwise distance between distinct draws. Lower is better. This evaluates a spread of possible endpoints. A score in km has a different meaning from point-estimate error. Use the same draws across years. Require at least 90% simulated endpoints available in **each** forcing year for the primary comparison. Average windows within ID, then equally across IDs. The ranges below are percentiles from 10,000 resamples of IDs. Shared flows and years limit their interpretation.

For buoys that have lost their submerged anchors, the 15 m case with simple 1.2% downwind leeway gives the following results.

| Days | Kept / eligible | IDs | Right year | Shifted years | Advantage, 2.5–97.5 percentiles (km) |
|---:|---:|---:|---:|---:|---:|
| 15 | 107 / 107 | 92 | 66.6 | 169.7 | 88 to 118 |
| 60 | 90 / 94 | 75 | 210.3 | 335.0 | 94 to 158 |
| 180 | 56 / 78 | 48 | 606.4 | 897.4 | 198 to 386 |
| 365 | 11 / 45 | 11 | 994.6 | 1022.4 | −220 to 294 |
| 508 | 0 / 26 | 0 | — | — | — |

At 508 days none of these 26 observed windows passes the 90% rule for either wind-added buoy model. The surface-current-only case retains 13 IDs (987 vs 1,177 km, advantage range −14 to 407 km). Only two drogued windows are available. With 50% minimum survival, the 15 m wind case keeps 11 IDs with advantage range −84 to 363 km. Artificially freezing all lost particles in place gives a positive 78 to 644 km range over 23 IDs. This choice changes the question and illustrates sensitivity to handling of exits. It cannot establish drift skill at a specific island or resolve individual sonar blanks.

After installing the dependencies above, run `python annual_skill.py --audit` for an offline recalculation or `python run_passage.py annual` to rebuild. Add `--packed` if the three forcing arrays and the wind latitude axis are already present.

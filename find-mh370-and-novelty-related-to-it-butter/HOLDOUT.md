# What can later temperatures recover in a blind test?

**In this model, even perfect synthetic readings provide little help with the original launch latitude. They carry much more information about the position on the day the record begins.** The first 15 days do better for that task than the whole record with this distance measure. A real shell has additional uncertainties and the [observed early drop is poorly represented](FLEET.md).

| What the predictor sees | Median error for 25 February 2015, km | RMS error for 8 March 2014 band centre, ° latitude |
|---|---:|---:|
| Arrival window only | 648 | 2.994 |
| Unrelated temperature series | 649 | 3.010 |
| First temperature | 463 | 2.973 |
| Record mean | 503 | 2.975 |
| First 15 days, including day zero | **124** | 2.889 |
| Days 24 onward | 327 | 2.900 |
| All 49 dates | 202 | 2.888 |

These are arithmetic means of two fold summaries in the nominal test model. On the separate 10° and 20° cases, first-15-day median distances are 121 and 134 km, against full-record distances of 200 and 213 km. Equal weights on all dates can reward later similarities after the particle has left the location of interest. With 0.5 °C standard deviations on both a series-wide Gaussian offset and independent Gaussian noise on each observation, the nominal full-record result worsens to 328 km and 2.936°. These noise magnitudes are sensitivity tests.

## Procedure

1. Use only simulated arrivals from [the 508-day experiment](FLEET.md) within 200 km at day 508 with a full temperature series. Keep the model, currents, shell age and observation days fixed. Take synthetic temperatures at the 49 dated samples in the Herbert V4 file. The observed shell values play no role in choosing neighbours.
2. Hold out all odd launch indices across all models and train on the even indices from the nominal, 10° and 20° runs. Then reverse the split. This prevents reuse of a held-out position or noise seed across leeway cases. The folds still share weather, ocean fields and dynamics, an optimistic model test. Each model is evaluated separately. No use of exact endpoint coordinates in prediction.
3. Use Euclidean distance in temperature space to retrieve 80 neighbours. Average their longitudes and latitudes for the 25 February estimate, and their launch band centres for the arc estimate. The no-temperature baseline takes the corresponding mean of the whole training pool. Use WGS84 distances for the former and latitude errors for the latter. The unrelated control shuffles the association of full training records with positions and sectors.
4. Also compare predicted shares of four 3° launch sectors using the multiclass Brier score. Skill is one minus the mean squared probability-vector error divided by the corresponding error from always predicting training sector frequencies. Full-record skill at 80 neighbours ranges from −7.43% to +1.89% across eleven tests, +0.64% nominal. At 20 and 320 neighbours nominal skill is −2.34% and +1.30%. The synthetic experiment establishes performance of this estimator under these assumptions. It does not bound every possible method.
5. The chronological subsets are exploratory. There is no evidence that a single estimated February coordinate from the real profile would achieve the synthetic error.

[Full results by model, noise, fold and neighbour count](results/holdout.csv) · [Temperature subset tests](results/ablation.csv)

After the [README](README.md) environment setup, run the following. The first step reuses cached simulations when present. Data sources and credits are in [FLEET.md](FLEET.md).

```sh
.venv/bin/python experiments.py main
.venv/bin/python predictability.py
.venv/bin/python ablate.py
```

# Can two March 29 photo groups locate a common launch?

The positions used in [Iannello's 2017 example](https://mh370.radiantphysics.com/2017/11/25/possible-mh370-debris-seen-in-aerial-search-in-spring-2014/) are 273.51 km apart. He and David Griffin described how current shear can separate debris from nearby starts. This test asks a narrower question. **Does a very close deterministic fit from the proposed neighbourhood transfer to a second current estimate?** It fails for the best fits here. The results neither exclude an origin near 29.7°S nor establish that these objects had a common origin.

| Near 15 m, nominal field time | Worst GlobCurrent miss | Worst GLORYS12 miss |
|---|---:|---:|
| Best grid fit using only GlobCurrent | 8.33 km | 255.60 km |
| Best grid fit using only GLORYS12 | 363.79 km | 3.79 km |
| Best grid fit requiring both | 40.20 km | 39.42 km |
| Requiring both with continuous tuning | 37.33 km | 37.35 km |
| Grid fit to an artificial pair 85 km farther east along the line | 25.90 km | 26.19 km |

The table uses a **30-minute-step replay** at selected solutions. Grid selection used a coarser 3-hour maximum step. These models share observations and the same wind product. A cross-product test probes sensitivity, not independent statistical confirmation. Median 21-day errors on measured regional drogued buoys are much larger than the 37 km joint fit. [Buoy check](WATER.md)

## Selection and stress tests

* Use workbook rows 5832 and 5853 at 28.392778°S 97.775°E and 29.19333°S 95.125°E. Treat 07:50:02 and 09:14:37 as UTC on 29 March 2014. The digitization clock and precise object fix are uncertain. Source and compass-label handling in the [README](README.md). Targets were selected in the 2017 article, not sampled at random from the ocean.
* Start at 00:25 UTC on 8 March on a 500 m lattice inside 15 NM of 29.7°S, 98.56898°E. Interpolate longitude as a cubic spline in latitude on the southern branch of the [GA survey arc](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0). Treat this as a reference, with no aircraft or seabed likelihood assigned. There are 9,705 starts. Use the [same two ocean products and 66 added wind responses](WATER.md) at each of two common depths. A pair shares one start point. Each object can have a different wind response, held constant for 21 days. No diffusion here.
* For each start independently minimize each object's worse miss across products. Then take the larger of those two errors and minimize over starts. This exactly searches the finite product of two wind grids without enumerating their Cartesian product. With the settings re-tuned independently by model, a common launch can achieve 8.67 km at depth. With fixed settings across models, none achieve 25 km. At 50 km there are 241 passing starts at depth, 404 near surface. At 75 km there are 3,622 and 4,354. These counts are highly dependent on tolerance and sampling. [Grid, time-step and field-time tests](results/pair_grid.csv)
* Slide the pair −120 to +120 km in 5 km increments along the same WGS84 geodesic, preserving the separation and times. Negative shifts move northeast. Rank controls on the same grid using 3D chord distances, then evaluate chosen solutions on the ellipsoid. **23 of 48** translations improve the 40.20 km result at depth, **24 of 48** improve the 42.28 km near-surface result. This deliberately checks how easily positions of the same shape fit. It does not reproduce flight search effort, detectability or a random false-positive distribution. [Translated targets](results/translations.csv)
* Search continuously for counterexamples with differential evolution in six variables (two launch offsets and two wind parameters per object), eight seeds per combination of depth, field time and minimum wind response. A circular boundary penalty is used, with outside solutions discarded. The best within-disk example across settings reaches 35.44 km. This is an achieved fit, with no claim of a global optimum. Moving the selected near-15 m noon solution **1 km** in 24 directions gives a median worst error of 54.83 km. At **5 km** it becomes 138.27 km. These perturbations can leave the original disk. A 0.1 percentage point wind change for one object gives a median of 49.53 km across both objects and signs. [Continuous search](results/minimax.csv) · [Sensitivity](results/perturbed_summary.csv) · [Individual replays](results/perturbed.csv)
* On a separate 2 km grid along the arc from 27 to 33°S, including offsets up to 46 km, the smallest shared-setting error is 33.34 km near 30.157°S, 98.563°E, about 51 km from the example centre. This is an in-sample fit only. The artificial controls, position sensitivity and drifter errors argue against treating that point as a search recommendation.

## Reproduction

Run `python3 pair_check.py` to check the published comparisons offline. This recomputes ranks and maxima from CSVs only. For the full run use the environment and field downloads in [README.md](README.md) through `python fields.py`. The underlying Geoscience Australia GeoJSON had SHA-256 5932f92aa73d53a8bd10e8cc1330416d1c6fb1fad4efdff62ecbe8f64dd79f69. Product and wind attribution in [WATER.md](WATER.md).

```sh
python pair_fields.py disk 0.5
python pair_fields.py belt 2
python pair_fields.py disk 1 --shift 0
python pair_fields.py disk 1 --hours 1
python pair_fit.py
python optimise.py
python counterfactual.py
python pair_check.py
```

The optimization search can vary across compiler and SciPy versions. For exact replay of just the selected candidates, run `python counterfactual.py` from the pinned checkout after the field downloads and before any other script above. Delete the locally generated data/cloud_*.npz cache before changing the numerical scheme.

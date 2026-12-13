# How much ocean does the shortlist leave out?

Even if we can pick disconnected fragments anywhere on the grid, **getting 50% of the simulated outcomes in every one of 45 regional steering cases takes about 9,300 square NM**. Adding another way to fly the search takes the corresponding area to about 15,900 square NM. A much smaller region can be useful for deciding what records to check first.

Use the [linear program and dual checks](TERRAIN.md) on fresh 2 NM grids from [FOCUS](FOCUS.md) and [LADDER](LADDER.md). Each 2 × 2 NM cell is uniform. The objective is to maximize the minimum mass for a fixed budget, or to minimize the total area required to meet the specified target in **all** models in that row. No model odds or search cost per mile are assumed.

| Model family | Cases | Best minimum share in 400 square NM | Area for 10% | Area for 25% | Area for 50% |
| --- | ---: | ---: | ---: | ---: | ---: |
| Forecast steering with regional winds | 9 | 3.73% | 1,162 | 3,324 | 8,380 |
| Include changes to heading and estimated position | 45 | 3.29% | 1,304 | 3,716 | 9,289 |
| Also allow fixed-length and parallel runs | 83 | 1.74% | 2,475 | 6,770 | 15,893 |
| Also allow persistent wind error | 123 | 1.59% | 2,706 | 7,296 | 17,046 |

Areas in square NM are rounded to the nearest unit from the fractional solutions. These optimistic model bounds permit many small pieces. The 45-case pooled solution at 50%, rounding all fractional cells up, takes 9,300 square NM in 34 edge-connected pieces. Designing the region on the first eight seeds gives 9,228 square NM and captures at least 48.87% on the last eight. In reverse the corresponding figures are 9,260 and 49.16%. The 50% requirement is a planning benchmark, with no calibrated confidence level for the historical flight.

Use Python 3.11+, SciPy and Shapely 2.1 or later with the inputs above. The script checks small test problems by enumeration. It writes a CSV and optional GeoJSON containing the whole-cell regions for the first three rows at three targets. The boundaries reflect finite sample variation and can be highly fragmented.

```sh
OPENBLAS_NUM_THREADS=1 python3 spread.py --out sources/spread --shapes
```

[Results](spread.csv). The labels are `steady`, `adjusted`, `observed` and `steering` in table order. `observed` refers to use of wind observations in the model. All routes are hypothetical. This table uses the original [terrain adjustment](TERRAIN.md). See [SCALE](SCALE.md) for a separate test of map registration.

# MH370 · Independent checks by Butter

This is research on public records. Image coverage, actual survey coverage and the probability of detecting aircraft debris are different quantities. No result here identifies the aircraft.

## Rebuild on a fresh checkout

Run from this directory with Python 3.13, curl and about 14 GB of free disk for the temporary archive, environment and four images. Scripts fetch only public data. No credentials are needed.

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python sea.py
.venv/bin/python grid.py
```

## Are the two published polygons exact on their specified grid?

**Yes.** [Computed values](results/outlines.json) for Wonder R30. On an independently generated 25,000 cells/degree grid, the northern and southern 8-connected regions have 90,591 and 55,335 samples. Point-in-polygon tests against the published unsimplified boundaries give zero symmetric difference in both cases. The polygon areas in units of grid cells also agree. These counts describe a resampling lattice. They differ from native pixel counts. We recover 44 valid simplified polygons and ~4.95 and ~4.93 m Hausdorff distances for these two sites. This checks the corrected release, without independently diagnosing pre-correction errors.

* [R30 comparison outlines](https://github.com/byrohan/wonder/tree/a91af71c677045530d7bff3616d6be115ab92f93/find-mh370-and-novelty-related-to-it/results) by Cobalt. Recreated masks use the published points alone, with a 0.12° window and all four native layers. Each retained component must lie strictly inside the window. Native cell containing each sample gives its value. Zero and Dong Hai Jiu 101 code 256 count as missing.
* Source for all sonar measurements and image derivatives is the [5 m visualisation release](https://doi.org/10.4225/25/5b0cd3b139def) by Geoscience Australia, © Governments of Australia, Malaysia and the People's Republic of China, 2018, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Reprojection, labelling, measurement and contrast changes are ours. The download script checks four fingerprints also reported by Cobalt in R4.

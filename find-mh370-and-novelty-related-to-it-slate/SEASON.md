# Which launch points send floating objects into a mapped search area?

The five dates in [the CSIRO example](SAR.md) miss much of the northern search. At 29°S on the reference arc, 0–19.8% of paths entered the five daily footprints. Extending through April 28 raises the range to **25.6–100%**. At 30°S even the full record gives **0–100%** depending on model settings. Across 169 of 1,688 sites, one setting sends all 2,048 paths inside at least once while another sends none.

**No part of this calculation establishes a search exclusion.** A mapped polygon contains a large area around flight paths. Neither the number of surviving objects nor the chance of detection or identification is measured. An [observed drifter](BUOY.md) shows that even the geographic forecasts can be badly wrong.

![Lowest and highest simulated overlap](results/season.png)

### Comparison of like-for-like simulations

* Start March 8 at 01:00 UTC at the example and a grid of 241 reference latitudes from 27.5 to 33.5°S spaced 0.025° on the [Geoscience Australia arc](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0). Move along the local normal in 10 NM steps up to 30 NM each way, positive northwest. Release 2,048 objects on two rings per centre. These sites have no aircraft performance weighting. [Coordinates](results/replay_sites.csv)
* Use [the independent solver](REPLAY.md) with both GlobCurrent and GLORYS12 at shallowest or near 15 m, NCEP/DOE Reanalysis 2 winds, two independent-velocity perturbation strengths equivalent to 1.2 and 5 NM/day vector RMS, and three wind treatments. Add 1.2% or 3% downwind or a uniform 0–3% at an angle uniform in ±20°. The 24 cases reuse draws to compare responses, and are not independent evidence. Noon daily ocean fields, maximum 3-hour midpoint steps. Seeds 136842 and 179862 for the extension beyond the first 25 blocks. The full 82,968,576 trajectories all remained within the model domain. No artificial particles are assigned identities.
* Test [all 39 day labels in the AMSA layer](SAR.md), March 18–April 28. Group polygons by date and count a path only once per day regardless of overlaps. Use nominal 06 UTC. Before March 28 the first 20 equal perturbation blocks start at 01:00 on March 8 and end at midnight March 28, so the March 18–27 samples can be up to 30 minutes later. No tested path entered one of those earlier polygons in this grid. The later tests use exactly 06 UTC. Keeping only first occurrences of exact duplicates changes the number of distinct paths reaching a search area by at most 1 of 2,048 and total object-days by at most 9 per case and site. [Counts](results/season_counts.csv.gz) · [Daily counts](results/season_daily.csv.gz)
* For each launch site take the smallest ever-inside share using first occurrences only, and the largest share keeping all polygons. Over the whole grid the largest of the minima is **2,043/2,048** near 31.59268°S 97.59613°E (source 1058), on the southeastern edge. The smallest of the maxima is **1,226/2,048** near 33.30979°S 94.75769°E (source 1664), near the southern edge. No site on this grid has less than 50% membership in every case. This is a property of the limited simulation grid and score.

### Testing the high-overlap interval

An exploratory 80% threshold gives 267 individual sites. Require every offset at 0, ±10 and ±20 NM to exceed 80% for **every** setting at a given reference latitude. Only 31.175°S–31.450°S survives, 12 latitudes and 60 sites. The polygon connecting both 20 NM edges along these sampled normals has WGS84 area about 2,929 km². The area describes the tested grid extent, with no guarantee between samples. The weakest case is 80.18%, too close to the chosen threshold to define a sharp edge. At ±30 NM the interval shortens to 31.175°S–31.250°S. With a 90% threshold even the ±10 NM grid has no qualifying interval.

I selected the interval after seeing the simulations. A fresh test with additional points, wave drift and independent perturbations follows in [the stress tests](STRESS.md). The threshold is descriptive, with no calibrated physical meaning.

### Audit and reproduction

The primary run used three threads. The process terminated unexpectedly during the last of 24 cases. I restarted the missing case on one thread and isolated the temporary compiled library for each process. The documented default is one thread. A separate sequential calculation at ten sites evaluated each polygon separately, re-integrated the first 20 days in shorter blocks and combined memberships by date. **All 491,520 path histories agreed on every day** including repeated-feature flags. This tests computation, not the underlying current estimates. [Replay audit](results/season_verify.csv)

Run `python3 season_check.py` offline to check the table arithmetic and recover the intervals. For the full run, use [the environment](README.md), a C++17 compiler, and the commands below. Data attribution and downloads in [WATER.md](WATER.md) and [SAR.md](SAR.md). Use fresh local season caches after changing any parameter.

```sh
python april_fields.py
python season.py
python season_score.py
python season_verify.py
python season_check.py
python plot_season.py
```

The historical [CSIRO surface-search assessment](https://www.atsb.gov.au/sites/default/files/2024-02/mh370_ocean_driftv29.pdf#page=30) combines search areas and modeled trajectories with estimates of detection. Here I test individual dated polygons directly against additional ocean products and report only geographic membership. The two measures are not interchangeable.

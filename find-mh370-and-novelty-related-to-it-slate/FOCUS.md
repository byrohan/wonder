# Two public sonar gaps point to different surface-search records

**The date worth checking for the southern R4 image gap is March 19, 2014.** Under a wide range of assumed drifts, virtually all its modeled opportunities in the public search polygons come from this single date. For the northern gap the corresponding records are March 28 to April 1. This identifies different records to inspect. It does not establish a gap in sonar acquisition, an effective surface sweep, or which location is more likely to contain an aircraft.

![Conditional proximity for the southern R4 launch](results/focus.png)

### Dated comparisons

Use Cobalt's two [public image blanks from R4](https://github.com/byrohan/wonder/blob/511adac4a06ccaf7b29be295f183a60390dfedce/find-mh370-and-novelty-related-to-it/SONAR.md) as launch centres. The test takes the coordinates as hypotheses. It does not repeat the sonar analysis.

| Centre | Ever inside a dated area | Ever inside without March 19 | Inside on two or more days |
|---|---:|---:|---:|
| North, 33.87390°S 94.45410°E | 185–4,096 | 185–4,096 | 0–4,075 |
| South, 37.94154°S 87.82790°E | 0–4,096 | 0–137 | 0 |

Each range spans 40 scenarios, each with 4,096 paths. Use [the same two products, depths, dispersion rates, wind responses, passive and wave alternatives](STRESS.md) with fresh seed 991037. Tests are at nominal 06 UTC, March 18 to April 28 on the 39 dates available. The [initial time blocks](SEASON.md) put the first two samples near 06:29 and 06:26 UTC. I also repeated March 19 at exact hours below.

* North has memberships only on March 28 through April 1 at the central point. At the southern point and all **24 surrounding centres**, every nominal membership is March 18 or 19. Dropping March 19 leaves at most 3.35% of southern paths at the central point, or 4.15% even counting any of three times on other dates. March 19 is therefore disproportionately important for interpreting the southern case.
* Compare eight bearings at each radius. At 2 km from the southern point, the median absolute change in the share ever inside is 1.45 percentage points and the maximum 15.36 across bearings and settings. At 25 km these become 14.90 and 99.27. Northern 2 km changes have median 0.85 and maximum 14.23 points. These do not single out either blank relative to its neighbours.
* In the wider model set the [previous low-overlap example](SEASON.md), source 1664, now gives 31–3,144 of 4,096 paths inside. The highest-minimum example, source 1058, gives 4,041–4,096. A first trial with a smaller domain lost 611 trajectories among the south point and controls. I expanded the current fields and replayed all sites. The table above uses the expanded version, with no lost paths. [Final counts](results/focus.csv) · [Initial domain check](results/focus_base.csv)

### A polygon hit does not imply proximity to a flight leg

[ATSB Figure 12 and Table 10](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=31) describe four aircraft and **40 NM** spacing on March 19. The AMSA D12 feature has conspicuous rounded ends. I fitted circles to 13 visible arcs after projecting WGS84 coordinates to an azimuthal equidistant plane at 40°S 88°E and rotating it by 36°. Least squares on squared radius gives radii 37.024–37.155 km and spacings between adjacent northeastern cap centres of **74.064–74.101 km**, close to 40 NM (74.08 km). This supports the scale of the reconstruction. No cap fit proves where an aircraft actually flew.

Connect six pairs of opposing ends by straight segments. For the northernmost row, only the northeastern cap is complete. Terminate the candidate segment one fitted radius below the change in outer edge direction at vertex 584 of the zero-based ring. In a second reconstruction make that row parallel to its neighbour. Also move all candidate axes by ±5 km perpendicular to the local horizontal. No turns or unobserved extensions are invented. All 06 UTC simulated positions in this test lie eastward along the rotated axis from the truncated end. [Cap measurements](results/march_caps.csv)

Re-integrate the southern example at hourly UTC fixes from 00:00 to 12:00 March 19 with maximum one-hour RK4 steps, daily perturbations starting at 01 UTC on March 8, switching to midnight updates on March 19. Test projected distance to the nearest of the seven finite segments. Cutoffs of 1, 2, 5 and 10 km are **illustrative**, without a detection model.

* At exactly 06 UTC, **six scenarios put all 4,096 objects inside the polygon**. Yet the counts within 5 km of the central inferred axes are **0, 10, 17, 50, 155 and 1,253**. These six examples were selected by their complete polygon overlap.
* In the zero case (GLORYS12 shallowest, 1.2% downwind and 1.2 NM daily spread), median distance to a candidate axis is 19.90 km. Only 28 paths enter the 5 km threshold at any sampled hour with the central lines. Vary the fit and move the lines and the 06 UTC count spans 0–79. In contrast, the 1,253 case (GLORYS12 near 15 m, 3% windage and 1.2 NM spread) ranges from 258 to 2,195 across the geometry choices.
* The counts compare whole segments with simultaneous snapshots. Real aircraft spend time travelling along a leg. Actual timing, turns, navigation, radar response, visibility, object abundance and current error could change these numbers entirely. Even a close approach in this simulation cannot establish a sighting. A useful independent test would obtain the actual March 19 leg times and spacing, especially on the northeastern portion of the northernmost leg.

[All axis and timing tests](results/march_axes.csv) · [Hourly central counts](results/march_hours.csv) · [AMSA source and use notice](SAR.md)

### Reproduction

Run `python3 focus_check.py` offline to check the calculations in the published tables. For full regeneration, install requirements as in the [README](README.md), then run the following. Public product sources and credits in [WATER.md](WATER.md) and [STRESS.md](STRESS.md). Cobalt identified the public WAVERYS store. These scripts are independent.

```sh
python april_fields.py
python wave_fields.py waves check_glob check_g12
python focus.py --narrow
python focus.py
python march19.py
python focus_check.py
python plot_focus.py
```

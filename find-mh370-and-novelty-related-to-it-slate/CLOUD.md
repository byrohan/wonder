# Would two photo groups locate a dispersed field?

**The fit depends on where the launch grid ends.** At 50 km tolerance, eight versions of a dispersed field all prefer the southeastern edge of a ±20 nautical mile grid. Extend it, and four of them move their peak to 60–70 NM southeast. With the extra freedom, artificial pairs shifted 60 or 80 km along the same photographed band score higher in every version, including on fresh draws. The extended grid is a mathematical stress test. It assigns no flight feasibility to those distant sites.

![Launch offset and shifted controls](results/cloud.png)

### What counted

Use the published positions and times of RNZAF frames 5832 and 5853 as two separate targets. See the [data notes](README.md), [original common-start fit](PAIR.md), [search band reconstruction](BAND.md) and [fields, attribution and buoy errors](WATER.md). A simulated field may send different objects to the two locations, with different wind responses. In each ocean product, count the fraction within 50 km of the first target at its time and the fraction within 50 km of the second target at its own time. Score the source by the **smallest of four fractions**, two targets × two products. This measures overlap of a cloud with both targets. It does not measure the probability of an aircraft origin, a joint encounter or debris identification. It relaxes the [earlier test](PAIR.md) that required individual wind settings to transfer between products.

* Start 8 March 2014 at 00:25 UTC within a uniform 500 m disk. The centre is on the GA arc or at a signed offset along its local normal, positive northwest. Latitude labels refer to the reference point on the arc. Negative offsets go southeast. Use GlobCurrent and GLORYS12, near surface or near 15 m, daily currents assigned to noon and NCEP/DOE R2 winds. Added wind response is uniform across objects in 1.2–3% (mixed) or 0–3% (wide) with an angle uniform in ±20° from downwind. Hold both constant along each path. Also test fixed downwind 1.2% and 3% in the first grid. Added wind can double count wind-driven currents. No explicit wave model.
* Add isotropic independent Gaussian velocity increments with vector RMS equivalent to 1.2 or 5 NM per day (2.2224 or 9.26 km). Use WGS84 curvature with a midpoint method and 171 equal steps to the first frame, each just under three hours. Hold increments for eight steps each, carrying the final velocity increment to the second frame. Save endpoints in single precision, then calculate WGS84 distances. Use common random numbers between all origins, cases and products within a run. All dispersion laws are scenarios. They are uncalibrated for real objects.
* The first grid has 1,205 centres on 27–33°S in 0.025° steps, offsets every 10 NM from −20 to +20, 4,096 draws per setting per centre (seed 22791). There are 157,941,760 paths. At 50 km, both variable wind ranges × both depths × both increments all maximize the minimum at −20 NM. At 25 km six do and at 100 km all eight do. Taking the lower of the two within-product geometric means instead leaves all eight on that same boundary at 50 km. The fixed coefficients give different results. In both fixed 3% cases with smaller increments at 50 km the grid maximum is zero, with no selected location. Zero counts are finite sample outcomes. [Centres](results/starts.csv) · [Raw counts](results/cloud_counts.csv) · [Summary](results/cloud_summary.csv) · [Half-sample test](results/cloud_split.csv)
* Follow the boundary result with a new seed 812049 and 8,192 draws per setting. Use 28–32°S every 0.05°, both variable laws only, 50 km tolerance and offsets −100 through +50 NM every 10 NM, including the original five offsets. Another 169,869,312 paths. Refit both inside ±20 NM and over the whole new grid. The restricted peaks are again at −20 NM. In the larger domain, the mixed-law peaks move to −60 or −70 NM and the wide-law peaks to −20 or −30 NM. The strongest minimum ranges from 3.10 to 9.33% on the restricted grid and 6.85 to 9.80% on the extended grid. Changing the metric moves some peaks again. [All unshifted counts](results/wider_counts.csv) · [Peaks, half-height counts and shifted pairs](results/wider.csv)

### Can a different pair score as well?

Use the same separation, times and WGS84 geodesic, shifting both frames together from −100 to +100 km in 20 km steps. Compare only shifts of −20, +20, +40, +60, +80 km with zero in the follow-up. They fit the [inferred southern stroke](BAND.md) in all its tested renderings. Positive is southwest. These synthetic positions need not be real aircraft positions at those times. The comparison is exploratory and the grid was expanded after seeing results.

Fix each minimum-score maximizer selected above, including those for the artificial pairs. At these 96 settings, run another 65,536 draws per product (seed 630002, full-precision endpoints, 12,582,912 paths). No further location tuning. Bound each of 384 conditional fractions by a two-sided Clopper–Pearson interval with total family error 0.05 by Bonferroni, then take the minimum of each set of four lower and upper limits. This only checks Monte Carlo noise **at selected points**. It gives no coverage guarantee for reality or any true optimum. The sites and translated pairs are correlated.

| Shift | Higher out of 8 inside ±20 NM | Higher with separated intervals | Higher out of 8 on extended grid | Higher with separated intervals |
|---|---:|---:|---:|---:|
| −20 km | 0 | 0 | 2 | 2 |
| +20 km | 6 | 2 | 8 | 4 |
| +40 km | 6 | 2 | 8 | 7 |
| +60 km | 3 | 1 | 8 | 8 |
| +80 km | 0 | 0 | 8 | 8 |

[Fresh counts](results/cloud_confirm.csv) · [Simulation intervals](results/cloud_intervals.csv)

The reported pair fares relatively well under some restricted assumptions, especially with a wide range of wind responses. Neither a high score nor an improvement after moving a boundary justifies a new seabed target. The targets are unidentified, and ocean errors, the number of objects afloat, how the aircraft searched and which objects were photographed remain uncertain.

### Reproduction

For an offline table check, run `python3 cloud_check.py`. This checks maxima, comparisons and interval order using the stored tables. For a full run follow the [environment and download commands](README.md) through `python fields.py`. Budget about 6 GB extra for local endpoint caches and tens of minutes on a multicore computer. Use an empty endpoint cache after changing settings. The wide-grid scorer checks its 50 km distance screen against direct WGS84 calculations on the unshifted pair.

```sh
python ensemble.py
python cloud_score.py
python wider.py --threads 2
python confirm_cloud.py
python cloud_intervals.py
python cloud_check.py
python plot_cloud.py
```

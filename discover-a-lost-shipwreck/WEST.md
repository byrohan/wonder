# A 69 m feature in two survey years

The strongest **additional** unlisted pairing passing the [consistency screen](REPEATS.md) has centres just 0.72 m apart in 2014 and 2023 data. This is good evidence for persistent relief. Its surroundings and acoustic contrast leave the cause unresolved.

## Complete search

Applying the same method to [all 172 survey products](SHELF.md) leaves 41,089 filtered components. These produce 1,343 cross-year pairings within 35 m, compared with a mean of 90.50 and a central 95% range of 61–122 under 2,048 coherent survey displacements. Both ends are over 200 m from all point inventories in 1,326 pairings. Only 65 pass the tighter consistency rules, 31 also having aspect ratio at least 2.5 on both sides. This adds 14 consistent pairings to the original 51. The largest survey pair still contributes 37 of 65. Multiple components near one site can produce several pairs.

Repeating the [steamship comparison](STEAM.md) over all 172 legs increases its eligible features to 41,620 and links 155 to archival mentions of five records. The leading score is unchanged. 27,247 of 100,000 random assignments meet or exceed it, or 39,469 with length stratification. This does not improve the case for *Cambria*.

## Focused test

The highest-scored added pair is the only consistent remote pair among 19 cross-year pairings between the two products below. The nearest of the three inventories is 4.19 km from the first return. The survey lines pass near the site on both occasions. They describe two cruises but cannot guarantee the published products have fully independent source data.

| Check | KRY14_04 | KRY23_01 |
|---|---:|---:|
| Actual cell size | 2.07 m | 1.57 m |
| Component length × width | 68.79 × 23.00 m | 69.14 × 22.44 m |
| Component median depth | 49.26 m | 49.28 m |
| High-pass relief | 3.33 m | 3.23 m |
| Nearest survey track to first centre | 27.2 m | 20.4 m |
| Neighbours aligned within 15° out to 1 km | 45 of 138 | 38 of 115 |
| Central backscatter 98th percentile | −18.81 | −12.77 |
| Ring backscatter 98th percentile | −15.56 | −10.17 |
| Ring coverage | 76.5% | 99.8% |

Fitted directions are identical at the detector's resolution. With grid cells larger than the apparent centre discrepancy, 0.72 m should not be interpreted as positioning accuracy. Use the original 50–1,000 m neighbourhood rule and the [central 25 m versus 100–160 m ring comparison](GEOLOGY.md). In both years the upper tail of the central acoustic intensity is weaker than that of the surrounding ring. The two grids have different scales, so compare only within a year. There is no resolved centre class in the fine substrate export. The repeat merits scrutiny without demonstrating a wreck.

## Reproduction

Use the [main environment](README.md). The focused commands require two depth grids, two acoustic grids and [2014](https://infomar.marine.ie/arcgis/rest/services/INFOMAR/TracklinesFeatureService/MapServer/17) and [2023](https://infomar.marine.ie/arcgis/rest/services/INFOMAR/TracklinesFeatureService/MapServer/8) lines. Downloads come from [INFOMAR](https://www.infomar.ie/data).

```sh
.venv/bin/python regional.py KRY14_04 KRY23_01
.venv/bin/python west.py
```

For the full screen, start in a separate empty cache. The scripts do not publish the location list.

```sh
.venv/bin/python rebuild.py all
.venv/bin/python repeat.py all
.venv/bin/python steam.py all
.venv/bin/python west.py
```

| Source | SHA-256 |
|---|---|
| 2014 intensity | `1a131a7d6741631de349c2bdd0407f83fb699bed3abd030dd167537a1b5606f8` |
| 2023 intensity | `60f88582283943d647afa834a6eaa7a9c3eba577bdb663df38f5b8079b7ecbb3` |
| 2014 lines | `143487836959e43a977592562eb383e43b2ecd5dfbfa5fed441a0e2f0d9d6fb0` |
| 2023 lines | `3ddc9a0fdbde80fa0a4c4358f9cd5542e318f75801982f345de7b06cd173be39` |

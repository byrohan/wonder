# The Cork feature

**The most promising unlisted feature in this search is a roughly 88 × 31 m rise in about 53 m of water.** Individual soundings from both heads of the survey vessel show it. The feature gives a strong echo relative to the surrounding seabed. Its identity and novelty remain open. A rock outcrop, sediment ridge or acquisition effect still needs to be ruled out.

![Relative height in two-metre cells and comparison with 100 nearby sections](results/cork.png)

The left panel shows the median heights reconstructed directly from the sonar line. The right panel uses the published grids, which can combine multiple passes. The red point has the highest median backscatter contrast and the fourth highest median relief contrast. Both panels draw on the same survey. White gaps in the relief panel mark missing cells. The scale applies to the seabed, and the shape could include accumulated sediment or scour margins.

## How it was selected

In survey CV13_02, take the highest-scoring 5 m grid component over 200 m from all three point inventories. Its 88.8 × 28.7 m outline has 3.33 m of filtered relief at a reported depth of 53.3 m. The nearest GSI, NMS and UKHO records are 3.90, 3.44 and 3.46 km away. The nearest of 26,524 historical position mentions parsed from UKHO notes is 3.41 km away. These databases have omissions and positional errors. No search of public point data can exclude a nonpublic record.

The mapped substrate at the centre is mud to muddy sand. In the 2 m backscatter grid the 98th percentile within 25 m is −13.52, compared with −22.78 in a 100–160 m annulus. Local alignment is a concern. Two of three other elongated features within 1 km and 23 of 74 within 2 km have axes within 15° of this one.

The [survey report, section 4.6](https://gsi.geodata.gov.ie/downloads/Marine/SurveyReports/CV/CV13_02_Report.pdf#page=40) describes close inspection of wrecks. Among 677 [trackline records](https://infomar.marine.ie/arcgis/rest/services/INFOMAR/TracklinesFeatureService/MapServer/18), the nine GSI wrecks credited to this survey have four to six nearby lines each within 100 m. This feature has one, a 17.66 km pass within 12.8 m, aligned to within 1.26° of its long axis. This raises the possibility of a stripe along the vessel track.

## Test for a survey stripe

Sample 101 sections at 150 m intervals along the line, maintaining the target's signed cross-track offset. Each section spans 120 m along track with a 2.5 m sample interval. At each station subtract the average of the two flank medians (30–55 m on either side) from the central strip's 90th percentile (within 15 m). Take the median along the section. All sections have at least 99% coverage.

| Contrast | Target | Median of 100 others | Maximum of 100 others | Target rank |
|---|---:|---:|---:|---:|
| Height, m | 1.806 | −0.022 | 3.677 | 4 |
| Backscatter, grid units | 7.633 | 1.829 | 7.127 | 1 |

Vary the central half-width over 7.5, 10, 15 and 20 m and the inner flank cutoff over 25, 35 and 40 m. The target ranks 3–5 for height and 1–3 for backscatter. No other section matches or exceeds both contrasts under any of the 12 settings. This weakens the explanation of a constant stripe. These are descriptive ranks for a preselected feature. They cannot measure the probability of a wreck.

## Test with individual soundings

The [NOAA NCEI cruise archive](https://www.ngdc.noaa.gov/ships/celtic_voyager/CV13_02_mb.html) supplies the nearest line. Its compressed size is 314,895,480 bytes and SHA-256 is `6bec535bc4447e4c33cff2ffb69a297bffa26e5f9f177c8f421033bf29001ddb`. The reader follows the MB-System [record layout](https://github.com/dwcaress/MB-System/blob/master/src/mbio/mbr_em300raw.c) and [field units](https://github.com/dwcaress/MB-System/blob/master/src/mbio/mbsys_simrad2.h).

Decode 28,738 navigation fixes and 31,154 depth datagrams containing 7,807,320 beams. Interpolate projected fixes in time, rotate forward and starboard offsets with heading corrected for grid convergence and add draft. Keep 109,748 samples at 20–85 m depth within 160 m. Fit a plane by least squares to the 90–150 m annulus. Use height above that plane for local comparisons only. This simple reconstruction omits tidal corrections, antenna offsets and refined navigation.

Within 55 m, head one has 318 of 5,340 samples more than 2 m high across 41 datagrams. Head two has 1,231 of 8,970 across 69. There are 524 shared 2 m cells. Median heights in those cells correlate at 0.9827 with a median absolute difference of 4.4 cm. Both heads exceed 2 m in 62 cells. Correlation is 0.9557 at 1 m resolution and 0.9875 at 3 m. The heads share navigation, timing and vessel motion. Agreement is evidence for coherent relief, with common errors still possible.

At 2 m resolution, take the largest eight-connected patch inside 70 m at each threshold. Dimensions use the spans along its principal axes plus one cell.

| Minimum height | Extent in metres |
|---|---:|
| 1 m | 88.0 × 31.2 |
| 1.5 m | 84.9 × 30.8 |
| 2 m | 44.8 × 24.1 |
| 3 m | 27.1 × 17.9 |

The 99th percentile inside the first patch is 4.05 m. The wider window includes isolated spikes, with 101 samples above 5 m outside 55 m and none inside. A maximum over the entire window would be misleading.

## Reproduce

Run from this directory using Python 3.13 with the system unzip support described in [README](README.md). The optional last two commands remake the plot. The cache contains exact spatial data. Keep it private and share any location-specific evidence with the relevant heritage authority.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --no-cache-dir -r requirements.txt
.venv/bin/python regional.py --keep CV13_02
.venv/bin/python cork.py
.venv/bin/python alongline.py
.venv/bin/python soundings.py
.venv/bin/python -m pip install --no-cache-dir matplotlib==3.11.2
.venv/bin/python corkplot.py
```

**Most useful next evidence** would be a second crossing from a different heading or dated side-scan imagery showing structure. Compare with geological features and check restricted heritage records before claiming a discovery.

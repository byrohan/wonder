# Restricting the artificial pairs to the photographed search band

The two RNZAF groups and **all seven other located frames from 29 March** fall in the southern third of the same three-stroke band in the CSIRO chart. This provides a more specific check than [R162](PAIR.md), which shifted the targets without using the search pattern. It removes the most favourable artificial translations. The observed pair still ranks near the middle.

![Restricted control test](results/band.png)

## Recover the chart geometry

1. Read [CSIRO Part IV, Figures 2.1 and 2.2](https://www.atsb.gov.au/sites/default/files/media/5773567/mh370_ocean_driftiv_oct2017.pdf#page=10), by David Griffin and Peter Oke (2017). The [archived report](https://web.archive.org/web/20190406200453id_/https://www.atsb.gov.au/media/5773567/mh370_ocean_driftiv_oct2017.pdf) links to four [KMZ files](https://web.archive.org/web/20211124174541id_/http://www.marine.csiro.au/%7Egriffin/MH370/kmz/). Each has 199 trajectories with 34 positions from 8 March to 9 April. [Archive timestamps and checksums](bran.py). No underlying maps or source files are redistributed here.
2. In a local WGS84 azimuthal equidistant frame at 30.5°S 97.86°E, accumulate the length of every model path at triple pixel resolution. Blur by 0.72 display pixels and compress high densities. Fit the predicted white paths to the minimum RGB channel in the embedded JPEGs. Use the median of five low-windage panels per model and the separate high-windage panel. The different model paths, especially branches of the BRAN2015 cloud, make a mean trajectory misleading. I initially suspected a mismatch when looking at the mean. With all paths, the correct model wins **every** comparison, even with that plot omitted from the fit. [Matched and wrong-model similarities](results/cartography.csv)
3. A common four-parameter similarity in a 481 × 398 pixel frame gives 2.6403 km/pixel, origin (334.18, 210.60) and 1.476° rotation in the convention in register.py. Twelve fits include changes in line intensity, truncation to 24 recorded positions, each individual plot and four omissions. The photos do not enter the alignment. The fits are related sensitivity checks, not confidence intervals. [Parameters](results/alignment.csv)
4. Rotate the second long yellow band from the top of the March 29 panel to horizontal, with direction −18.65° in screen coordinates. Sample min(red, green) minus blue on a 0.1-pixel lattice, averaged across the two source figures. With cutoff 80, the band's mean width away from rounded ends is 81.26 km. Measuring the total coloured span versus cross-band position gives three peaks at −65.7, −55.1 and −44.9 chart pixels. Their mean spacing is 14.83 NM, consistent with 15 NM in [ATSB Table 14, printed p. 28](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=37). [Band measurements](results/band.csv)
5. Fit a quadratic to the southern boundary. The last stroke is the strip extending inward one third of the mean width, or 15 NM in a sensitivity run. Require each position to be in the actual coloured marking too. Use cutoffs 45, 80 and 115. All nine reported frame positions stay within the last stroke in all 72 combinations. The maximum absolute offset from its inferred centreline is 10.94 km. A chart stroke is very wide compared with object dimensions and cannot supply the precise flight track or visibility. This identifies a geometric selection effect, not nine independent observations or a shared origin. [All frame tests](results/anchors.csv)

## Which translated pairs still fit?

Retain both members in the full band or the last stroke. Under the pooled fit and cutoff 80, shifts −25 to +90 km in 5 km increments survive, leaving 23 controls besides zero. The smallest worst miss at depth is 34.45 km for +15 km versus 40.20 km observed. Near the surface it is 31.68 km for +35 km versus 42.28 km observed. Across 12 fits × 3 cutoffs × 2 width choices × 2 band rules the number of eligible controls ranges from 22 to 24, while the numbers improving on the real pair stay at 11 and 13 respectively. The selected search band was identified after examining the photo positions. These are synthetic positions with fixed observation times. They are not a model of flight timing, discovery probabilities, other chart bands or report selection. [Control results](results/restricted.csv) · [Underlying grid scores](results/translations.csv)

## Reproduce

Run `python3 band_check.py` for an offline consistency check. It recalculates ranks from the saved eligibility intervals and checks the frame and wrong-model comparisons. To regenerate geometry, install the requirements as in [README.md](README.md) then run the following. No ocean field download is needed unless also regenerating [the underlying translations](PAIR.md). The archive can be slow. The script checks original file hashes.

```sh
python bran.py
python register.py
python transect.py
python band_check.py
python plot_band.py
```

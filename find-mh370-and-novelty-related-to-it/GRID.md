# Check the shared corner of search blocks 18A and 19A

**The [southern blank](DEEP.md) falls at the scale of one map pixel from the northwest end of the line separating 18A and 19A.** Include both sides of the block boundary and the adjoining outer strip when looking up Fugro equipment logs, line joins, tow navigation, clipping boundaries and resurvey decisions. The public archive point is **37.94154°S, 87.82790°E**. This is a reference to records. The grid coincidence does not tell us why the hole exists.

![Grid reconstruction and image](results/corner.png)

## How close is close?

The [2017 operational report](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf) gives the grid in [Figure 52](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf#page=82) and [Figure 53](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf#page=84). These are November 2015 and June 2016 coverage snapshots from the same cartographic series. They are coarsely drawn surveys. A single image pixel spans roughly 1.46 km here.

* Register the original embedded graphics by their longitude and latitude ticks. Fit a Mercator projection with separate horizontal and vertical scales. The two base fits put the R4 point 0.46 and 1.13 km from the junction. The measured image coordinates are in [the sensitivity table](results/grid_corner.csv).
* Extract the white lines near their intersection, omitting the crossing itself. Test both Mercator variants, three colour thresholds, three arm lengths, straight lines versus local quadratics, and each possible single omitted tick. The 972 fits range from 0.075 to 1.477 km. The point falls on different sides of the divider across fits. The fitted map positions share errors. No confidence level attaches to this range.
* As a separate comparison, read 24 internal corners for the A blocks shown in Figure 52, from the 9A/10A to the 20A/21A divider, on both the northwest and southeast limits. Use a robust local line fit on both arms. Compare with **all 137** enclosed native deep-tow holes of at least 400 pixels. The southern centroid is the closest at a nominal **0.13 km**. The next closest is rank 56 at **10.53 km**. The 145.05° long axis of the blank is within 0.45° of the local divider. Lines of sonar coverage and the block grid follow similar directions generally. The angle alone carries little weight. The 130 m chart residual falls well below map resolution.
* I tested this association after noticing the proximity in the diagrams. There is no pre-specified significance test. These are map vertices, without surveyed corner coordinates. [Fitted vertices](results/a_block_corners.csv) and [all distances](results/corner_distances.csv).

## A check from three AUV campaigns

The campaign colours in [Figure 65, PDF page 97](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf#page=97) offer a separate depiction of the original autonomous underwater vehicle work. Using an RGB radius of 68 from each legend colour inside the search region, the closest mark to the southern point is 25.03 km away. The [direct AUV TIFF reading](results/campaign_native.csv) gives 24.50 km. The northern values are 39.67 and 39.37 km. No conclusions about later operators follow from this check.

Across RGB tolerances of 45–75, chart distances range from 25.03 to 27.06 km in the south and 38.98 to 41.06 km in the north. The apparent northern distance collapses to 2.51 km at tolerance 90, where dark grey backgrounds can qualify as magenta. At tolerance 68 all 80 completely AUV-filled deep-tow gaps in the comparison set of 137 have a campaign mark within 1.81 km of their centroid. Yet **32 of 52** with zero AUV fill also have a mark within 3 km. A nearby coloured mark can mean only that a mission was in the vicinity. Charts cannot establish infill at an individual location.

[Campaign distances](results/campaign_nearest.csv) · [Agreement with native images](results/campaign_comparison.csv)

## A vessel identification that did not hold up

The Fugro appendix [Figures 3.8 and 3.9](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf#page=229) separates Discovery and Equator tracks by colour. This looks like a way to identify a single vessel. It fails a useful local test.

1. Register the 150 m public ship bathymetry support mask against each map background in UTM 45S, the projection described by Fugro on PDF page 255. Fit a translation, rotation and scale by minimising squared mask difference. For Figure 3.8, compare five intensity cuts (165–195) over the whole map and two partial extents. All 15 fits sample a greener than red pixel at the R4 point, which would suggest Discovery. The base fit has a scale of about 1.63 km per pixel. A displacement of only two pixels already admits both colours.
2. Before relying on that interpretation, sample the same channel difference at all 34 Fugro deep-tow contacts with named vessels in the [pinned public GA-derived layer](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874). Only 25–26 classifications agree across fits. At the base setting, **all six contacts in block 18A list Equator, and three read as Discovery**. A contact is offset from its tow track and vessels may overlap. These are useful counterexamples to a simple colour attribution.
3. A supplementary transfer fits the Figure 3.9 campaign tracks to roughly 500 m AUV support cells and then matches background track bends across the two maps. A southern-only optimisation initially collapsed to an impossible 0.144 pixels/km versus about 0.52 by the map scale. Bounding scale to 0.46–0.57 and retaining all sensitivity runs still produces substantial scatter. The common-background fit removes one unmatched map-edge point with the largest residual. Its remaining 14 controls have RMS error 1.69 pixels. That uncertainty alone can cross a colour boundary.

**Keep both Fugro Discovery and Fugro Equator in scope.** The closest published contact is too far away to assign its line to the blank. Neither a named tow nor a reliable survey date has been recovered for the southern site.

[Map fits](results/vessel_fits.csv) · [Control sites](results/vessel_contacts.csv) · [Contact scores](results/vessel_scores.csv) · [Transfer sensitivity](results/vessel_transfer.csv)

## Reproduce

Run from the project folder in a Python 3.13 virtual environment. The audit needs only the small output tables and installed packages. The last command rebuilds from original data including the large downloads in [DEEP.md](DEEP.md), GA bathymetry and the [report archived by Embry-Riddle](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf). The PDF hash is pinned in `survey_grid.py`. Use `python run_grid.py` without the download flag if the four sonar TIFFs and deep tables already exist. Local rendered report pages are excluded from version control.

```sh
python -m pip install -r drift-requirements.txt
python run_grid.py --audit
python run_grid.py --download
```

The illustration reconstructs grid edges from fitted corners. The sonar crop and underlying bathymetry are from Geoscience Australia, Governments of Australia, Malaysia and China, CC BY 4.0. Reference arc and contact layer via F. Lilani, CC BY 4.0.

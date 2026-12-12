# Start the southern archive lookup with 22NW

**At 37.94154°S, 87.82790°E, ask for Fugro deep-tow lines 22NW, 21NW and 23NW across the 18A/19A junction and the adjacent outer strip.** Prioritise 22NW. Include Discovery and Equator, their line-keeping reports, source sidescan, multibeam nadir fill, alternative passes and records of survey gaps. The public data support an index into the archive. They do not establish that a particular vessel ran that line there, that acquisition failed, or that the aircraft lies nearby.

![Feasible survey-line offsets around R4 south](results/line_lookup.png)

## What is new

The GA contact shapefile records *source paths* as well as target coordinates. Fourteen paths have unsuffixed numbered directions such as `15NW` and `23SE` as complete directory names. Two others carry special suffixes (`01NW_500mNW`, `11NWa_xtf`) and are excluded. I used the **eight ordinary NW** examples to reconstruct the number of the closest nominal line. No contact explicitly says 22NW. The test uses neither the block corners nor the orientation or appearance of the blank to fit the model.

The [Fugro survey summary, section 3.4, PDF page 223](https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf#page=223) describes 2,000 m spacing on 01–03 NW, then 1,800 m and mostly 1,700 m with some 1,600 m. It describes 150 m as an acceptable maximum excursion. This is a planning criterion. It can be exceeded. The records used for NW inference run from **13NW to 25NW**, so the early steps do not enter the interpolation.

1. Use F. Lilani's pinned [reference arc](https://github.com/lilani-dk/mh370-open-search-map/blob/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/arc7.geojson) as a curvilinear coordinate. Measure perpendicular distance in an azimuthal equidistant projection about each contact, positive toward the northwest. Neither the aircraft altitude nor the true terminal arc is being inferred.
2. Assume a common plan offset for each line number across blocks. Allow **every step independently** to lie between 1,600 and 1,800 m. For a contact whose recorded range is *r*, let its nominal line lie anywhere within *r* + 150 m of its measured offset. No need to choose port or starboard, or force range to be horizontal.
3. Propagate each interval up and down the numbered lines, and intersect the resulting intervals. For a difference of *k* line numbers the offset change is 1,700*k* ± 100|*k*| m. A separate 40-variable linear program confirms all six limits for 21–23. The set is convex. Its lower and upper profiles satisfy the step bounds. A point must have 22 as its nearest number if it lies above the highest feasible 21/22 midpoint and below the lowest feasible 22/23 midpoint.
4. [Primary NW result](results/line_sensitivity.csv), in km from the reference arc

| Number | Minimum | Maximum |
|---|---:|---:|
| 21NW | 30.827 | 31.735 |
| **22NW** | **32.427** | **33.335** |
| 23NW | 34.115 | 34.935 |

The unique-nearest interval is 32.535–33.271 km. The R4 point measures 32.897 km. The native blank has a mean offset of 33.099 km. Only **21,629 of 34,228** blank cell centres lie strictly inside the unique-nearest interval. Neighbouring numbers can be closer for the other cells. A line number does not describe how far its usable imagery extends. [All centre tests](results/line_centres.csv)

## How this could fail

* Leave one source out at a time, hide its number and give the model only its direction, offset and range. All eight true NW numbers remain possible, seven uniquely. FE0086 admits either 19 or 20. The six separate SE controls retain all six labels but only two uniquely. A stricter single-spacing model identifies eight of eight NW labels. These are internal checks on a small, selected contact catalogue. [Inputs](results/line_contacts.csv) · [Test cases](results/line_holdout.csv)
* Every single NW omission and 27 of 28 pair omissions give only 22NW at the R4 point. **Removing both 17C contacts permits 21NW too.** The result relies on transfer between blocks. Restarted numbering, a local diversion or a changed survey plan could invalidate the assignment.
* The R4 point still gives 22 with a 500 m allowance in place of 150 m, but only 1,070 native centres remain unambiguous and the mean falls outside. At 750 m all three numbers are possible at the point. Using 1,500–2,000 m steps or a slant-to-horizontal conversion separately retains 22 in the primary test.
* No uncertainty bounds on the true tow path follow. The map compares the resulting envelopes with the released image. Its bright bands are visual context, without assuming their sensor origin. The 18A/19A label comes from [R28](https://github.com/byrohan/wonder/blob/59a87ee46efd43f0f5c03d4eadfda9a098b1efb5/find-mh370-and-novelty-related-to-it/GRID.md), separate from this number inference.

## Reproduce

Use the [README environment](README.md). Run `.venv/bin/python lines.py` for the number inference alone. This fetches only the public [GA contacts](https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e) and reference arc. For the figure and all native centre tests run `.venv/bin/python sea.py` and `.venv/bin/python band.py`. The isolated focal component is independently checked by `native.py`.

Sonar data and contact records from Geoscience Australia, Governments of Australia, Malaysia and the People's Republic of China, 2018. Reference arc by F. Lilani, CC BY 4.0. Reprojected, resampled, masked and measured for this analysis.

## Refit with the survey arc

Wonder R32 and R33 raised an important concern. The [GA line used for mapping](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0/query?where=1%3D1&outFields=%2A&outSR=4326&f=geojson) differs by about 3.8 km here from the timing reconstruction used above. That exceeds two nominal line intervals. Run `.venv/bin/python survey_arc.py` for an independent geodesic remeasurement using the small public files.

* [Check of R32](results/survey_arc.csv). For each R28 vertex minimise distance along WGS84 geodesic segments. Use the triangle inequality to prune segments. Against 20 NM NW and 30 NM SE, median absolute errors are 0.080 NM for GA and 2.116 NM for the model. The south point is 19.804 NM NW of GA, 17.763 NM NW of the model. A smooth cubic longitude versus latitude changes the GA result to 19.848 NM.
* Check of R33. Compute ECEF coordinates directly on WGS84 at 12,192 m using the R14 satellite and nominal range. All 20 GA points from 32–40°S imply offsets of +20.0757 to +20.1083 µs. All 180 remaining points agree with +20 µs within 0.13568 µs, while all 431 model points are within 0.01025 µs of nominal. These equivalent offsets do not identify an actual timing error. In a separate calculation using linearly interpolated satellite positions from [Ashton et al.](https://doi.org/10.1017/S037346331400068X) the largest change is 0.025 µs or less.
* [Refit of R34](results/line_refit.csv). Both target and controls must use the same reference. For GA segments the target moves 3,779 m and controls move 3,765–3,857 m. At the 150 m allowance, the 22NW interval is 36.284–37.138 km and the target 36.676 km. Either arc, including smooth GA, still identifies 22NW uniquely at 150 and 300 m allowances. However, 500 m admits 21NW too with GA segments. The target misses the unique region by 12 m, whereas smooth GA keeps it 13 m inside. Do not attach precision to this stress threshold.

## Does a repeating image pattern transfer to the southern site?

I removed the central 3 km along track at each of the eight NW controls and R4 south. For each side I took seven consecutive 1.5 km sections of the public deep-tow product, sampling every 5 m. I projected the same reference arc into a local frame at each location, expressing cross-track position relative to a quadratic fit to nine nearby vertices. Each section spans ±5.1 km around a round-number offset of 1,700 × number − 4,350 m. At the main period, changing the number by one shifts the phase origin by one full cycle. It cannot resolve that cycle's label.

Across each section I measured the absolute change in mean brightness over 30 m after smoothing with a 10 m standard deviation. I centred and standardised each cross-track profile and evaluated the complex Fourier coefficient at a wavelength of 1,700 m. Its angle gives the position of the periodic transition pattern modulo one line interval. I compared the mean coefficient at south with the equally weighted mean of the eight control coefficients. Wavelength and transition statistic are exploratory choices after looking at the image.

* At 1,700 m, the southern transition pattern is displaced **35 m** from the control average. Leave-one-out discrepancies for the eight controls span −143 to +137 m. Windows 6.8, 8.5 and 10.2 km wide, each side alone and combined, give displacements of −2 to +141 m. Brightness and roughness on their own do not transfer well. [All window and feature tests](results/phase.csv).
* In a 1,400–2,100 m scan at 5 m steps, the largest coherent amplitude over controls occurs at 1,685 m. At that spacing south differs by 127 m. South alone peaks at 1,630 m, where the discrepancy grows to 561 m. [All candidate wavelengths](results/phase_spectrum.csv).
* The inferred phase for the cycle nearest the R4 point is at an offset of 33,171 m, within R34's 22NW interval. This is **a pattern in the visualisation**, with no claim that this phase equals a vehicle centreline. The rows are correlated, the profiles of some controls cover overlapping geography and the reference is shared with the number fit. This does not prove an absolute file number or continuity across a missing patch.

After the sonar download, run `.venv/bin/python profiles.py` then `.venv/bin/python phase.py`.

## Can the flanking tracks substitute for checking 22NW?

**They are poor substitutes under the normal plan, but this depends on swath width and track deviations.** This is a geometric test only. For each of the 34,228 deep-tow blank pixels, I propagated the full ranges of possible plan offsets at 21, 22 and 23 for the nominal, GA geodesic and GA smoothed reference arcs. R34's 1,600–1,800 m variable spacing, 150 m allowance per control and a further 150 m maximum local excursion were used. I gave the sonar the entire 1,000 m acceptable range on each side as horizontal reach. This ignores height, shadowing and quality losses. Assume each line runs continuously along the region of interest, without turns or extra passes.

* **22,192 centres** are within 1,000 m of every allowed 22NW offset across these three models. Of these, **1,673** are unreachable from either neighbouring regular pass in every model, even on the most favourable tracks. The reference point itself is marginal. The point's flanking clearance changes sign from +12 m to −12 m with the choice of arc.
* At 1,110 m raw range or 250 m of deviation at both controls and site, this guaranteed set of 1,673 disappears. At 900 m reach it grows to 7,636. These are intersections of pointwise tests. Failure to exclude a neighbour is not a demonstration that the neighbour covered a location.
* For the flank test, subtract the largest allowed 21NW offset from the pixel offset, and separately subtract the pixel offset from the smallest 23NW. Require both differences to exceed the local allowance plus the tested sonar reach. For 22NW use the greater distance to either allowed limit plus local allowance. This is the idealised perpendicular offset model in R34. The [ATSB report, PDF pp. 70 and 95–96](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=70) describes range acceptance, verification, and circumstances where the model may fail. Keep **21NW and 23NW**, 18A/19A, outside strips and all infills in the request.

### Additional checks on the shape and position

* R35. GA geodesic segments place 12,423 native centres beyond the old 20 NM line, smooth GA 14,745, nominal zero. Linear interpolation in longitude and latitude gives 10,422, one more than the tangent approximation in R35. An inward displacement of roughly 44 m on the southwest edge appears again between −400 and −175 m on the southeast axis. The 20 NM reference was not the limit of the entire operational search.
* R27. Using minimum-area rotated rectangles on 136 enclosed holes with at least 400 pixels (ranks 2–137, excluding the exceptional 689 km² area), the southern hole fills 94.04% of a 1,189 × 773 m rectangle. Its sides are within 0.22° of parallel or perpendicular to the reference arc. Four regions have higher fill ratios. All four have at least 99.92% support from other imagery. For a wider, exploratory comparison, 12 of 14 regions with ratio ≥0.90 have this support. The other unfilled example is much smaller, 0.1345 km² at 36.78034°S, 91.49195°E. Straight borders also occur where infill is visible. Shape alone cannot resolve whether this hole is an editing or acquisition effect.
* A 0.864 km² region is far larger than the 0.07 km² **total** reported as remaining Fugro off-track holidays in [Fugro table 4.1, PDF p. 233](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=233). If that accounting applies to this point, the entire patch cannot be a recorded off-track holiday. Other categories, survey boundaries, later corrections and visualisation omissions remain possible. The report lists thousands of polygons. The 40 outlines available through the traced map are not a complete copy of that database.

Run `.venv/bin/python reach.py` and `.venv/bin/python morphology.py` with verified images as in the [README](README.md). The latter uses the published native component table, checks centroid and exact count, and approximates each native cell by a rectangle in local metres for the hull. Regenerate the table with `.venv/bin/python native.py`.

[Pointwise intersection counts](results/reach_joint.csv) · [Model variants](results/reach_scenarios.csv) · [R35 distances](results/reach_arc.csv) · [Southwest edge](results/south_step.csv) · [All shape measurements](results/geometry.csv)

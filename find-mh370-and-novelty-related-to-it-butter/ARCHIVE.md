# Archive references for the coverage check

The [preserved NCI catalogue](https://web.archive.org/web/20220221134801id_/https://dapds00.nci.org.au/thredds/catalog/iy57/catalog.html) for collection **iy57** explicitly listed separate spatial, navigation, metadata and processed products in early 2022. For a records query, give the geographic footprint and the layer names. Ask for the current equivalent of the original archive path, including changes since release.

* [GIS](https://web.archive.org/web/20220303032303id_/https://dapds00.nci.org.au/thredds/catalog/iy57/gis/catalog.html) had `gis/coverage/`, `gis/data_holidays/`, `gis/tracklines/` and `gis/contacts/`. In survey usage, a data holiday is a gap.
* [Navigation](https://web.archive.org/web/20220303032255id_/https://dapds00.nci.org.au/thredds/catalog/iy57/nav/catalog.html) listed `nav/Fugro_Equator/`, `nav/Fugro_Discovery/` and `nav/GoPhoenix/` among six vessel directories. Ask for underwater vehicle positions and quality flags, distinguished from ship positions.
* [Documents](https://web.archive.org/web/20220303032323id_/https://dapds00.nci.org.au/thredds/catalog/iy57/documents/catalog.html) included `documents/fugro_metadata_records/`, `documents/gophoenix_metadata_records/` and `documents/contact_reports/`.
* The [contact report list](https://web.archive.org/web/20220221134754id_/https://dapds00.nci.org.au/thredds/catalog/iy57/documents/contact_reports/catalog.html) has 669 entries. All 43 public GA contact codes and GP-031 have a filename match by code. The result is 49 candidate names. Four codes have multiple matches. The descriptive suffix in the shapefile may differ from the filename. A match establishes a lookup key, not file identity or what was inspected. Recorded modification times are not survey times.
* For the 18A indexing discrepancy use `Contact Report FD0215_Rev1.pdf`. For the two 2017 AUV records use `Contact Report FE0194.pdf` and `Contact Report FE0196.pdf`. The northern line reference is `Contact Investigation Report GP-031.pdf`. The contacts themselves are separate from the disputed areas.

I could retrieve directory listings but not the underlying archived spatial layers or those four individual PDFs through the historical file links. Current and archived links can change. The [public GP compilation](PHOENIX.md) was obtained separately. Do not construe a retrieval failure as a lost survey file. No information request has been sent.

Run `.venv/bin/python catalog.py` in the [README](README.md) environment. The script checks hashes of seven archived directory listings and the [GA shapefile](https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e). [Folder manifest](results/archives.csv) · [Report lookup table](results/report_names.csv).

## Independent geographic format and image checks

Run `.venv/bin/python packet.py` and `.venv/bin/python verify_packet.py`. The latter independently reads the exported coordinates and inner rings from the KML and GeoJSON, checks geometry validity and point inclusion and compares with R30 or the UTM rectangle. The northern feature has 54 polygon parts because the sampling grid allows corner contact. Preserve the full feature. S and N match exactly between formats, E differs by about 1.39 m² over 17.39 km² from KML rounding. The maximum sampled boundary difference in local metres is less than 0.001 m. This is a file-conversion check only. It says nothing about the absolute positional accuracy of the sonar.

With the original images downloaded by `sea.py`, run `.venv/bin/python margins.py`. Compute WGS84 azimuthal equidistant distances centred at each lookup. Query the closest occupied native pixel centre in the four source layers, including every positive pixel of value 1–255 within a ±0.04° window. Values are capped at 1,500 m, well beyond the margins tested. Count only blank grid samples farther than a specified shift plus 5 m to allow for pixel radius and rounding. A position error in any direction up to that amount cannot move a supported native pixel onto a retained sample under this test. This is a displacement scenario, not a claim that the registration error is that large.

| Shift tested | S retained | N retained | S reference radius | N reference radius |
|---:|---:|---:|---:|---:|
| 0 m plus rounding allowance | 98.7% | 98.4% | 366 m | 358 m |
| 50 m | 76.7% | 74.7% | 316 m | 308 m |
| 100 m | 57.8% | 53.4% | 266 m | 258 m |
| 200 m | 27.5% | 17.7% | 166 m | 158 m |
| 300 m | 6.8% | 4.3% | 66 m | 58 m |

The radii are conservative for blank **display** circles centred on the specified crosses. At the 100 m shift, approximate retained areas are 0.50 and 0.79 km², respectively. This result addresses only registration, not incomplete exports, data editing, missing sensors or actual sonar performance. Those explanations would survive any check of this type. [Format checks](results/geometry_check.csv) · [Margin sensitivities](results/image_margins.csv)

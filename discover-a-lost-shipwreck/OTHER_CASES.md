# Why the two closest archival matches are weak

The [archival shortlist](HISTORY.md) emphasises position, length and width. The ranking changes substantially in meaning once the origins of the fixes and the measurements are examined.

## *Osage*

The closest historical report is 815 m from an unnamed wreck, while the current UKHO position is 9.16 km away. The earlier point was also a later search location. Counting both mentions as evidence would count the same position twice. A [Royal Navy war diary entry for 20 December 1940](https://cd.royalnavy.mod.uk/-/media/rnweb/locations-and-operations/navy-historical-branch/pdfs/1940/war_diary_naval_1940_12---day-16---day-31.pdf?rev=4f0da80184534f488b5f85f7edde8b9b#page=150) and the [RNLI's 1940 account](https://rnliarchive.blob.core.windows.net/media/1674/1940wys.pdf#page=137) support the general lightship vicinity. They do not supply a secure final resting position.

GSI's length of 64.2 m looks close to the ship's 61 m. Yet the nearest UKHO sonar entry gives 85 m and an upright, intact wreck. Both datasets refer to the same survey. To test how much to trust the apparent agreement, I centred on the highest-scoring component within 120 m of the GSI point. Its centre is just 11 m from the UKHO feature. The overlapping public survey sheets both cover it.

For each 5 m grid, sample a length profile along the reported axis. Bilinear sampling at 1 m intervals is for calculation only. Take the shallowest point within 5 m of the axis at each step, and subtract a background estimated by averaging the median in each of two flanking bands. Use three sets of bands (12–22, 18–30, 25–40 m). Count the connected run containing the highest central sample above each threshold. This is a relief measurement and need not recover hull length.

| Sheet | 0.5 m cutoff | 1 m cutoff | 1.5 m cutoff | 2 m cutoff |
|---|---:|---:|---:|---:|
| North | 59–70 m | 53–68 m | 50–55 m | 47–50 m |
| South | 75–87 m | 72–75 m | 68–71 m | 65–68 m |

Rotating by ±5° leaves a wide difference between sheets. The specific length match depends on the processing choice. The [NMS viewer](https://www.archaeology.ie/advice-and-support/locate-a-monument-or-wreck/wreck-viewer/) associates the name with another site, where the reported measured length is only 37.5 m. [McCartney, *Echoes from the Deep*, Appendix 2, printed p. 195](https://pure.bangor.ac.uk/ws/portalfiles/portal/49790289/9789464261165_Innes_McCartney_Echoes_from_the_Deep_ebook.pdf#page=198) instead proposes a third site using the dimensions, arrangement and damage of a 62 m wreck and archival testimony. The measured length of an unnamed feature alone cannot resolve these alternatives.

## *Jimmy*

The UKHO history records that the 1975 barge was lifted off the bottom and towed towards the strand. Its amended position was subsequently retained for filing. An early position lies 2.53 km from the unnamed 22 × 4.5 m footprint, and the filed one 1.89 km away. The historical dimensions are 21.9 × 3.7 m.

The nearest point on the [CSO's 2022 Wexford administrative polygons](https://services-eu1.arcgis.com/BuS9rtTsYEV5C0xh/arcgis/rest/services/CSO_Local_Electoral_Areas_National_Statistical_Boundaries_2022_Ungeneralised_view/FeatureServer/3) is about 2.19 km from the early position. The corresponding figures for the filing and candidate positions are 478 and 406 m. The administrative boundary is only a modern proxy for the shore and cannot establish where a tow ended.

| Site | Survey | Pixel spacing | Median depth within 100 m | Peak local relief |
|---|---|---:|---:|---:|
| Filing position | GEO17_02 | 2.39 m | 3.89 m | 0.07 m |
| Unnamed wreck | GEO15_03 | 2.33 m | 3.26 m | 0.62 m |

Both circles have full depth coverage. Relief uses elevation minus a valid-pixel mean in an 11 × 11 pixel window. Both depth ranges are broadly shallow enough to warrant checking against the 14 ft report. Survey epoch, reference level, position uncertainty and changing sand cover limit the comparison. One smooth patch at a filing position provides no positive evidence linking another wreck nearly 2 km away. This pairing remains speculative.

## Reproduction

Use the [main environment and inventory sources](README.md). The script fetches three [INFOMAR](https://www.infomar.ie/data) survey archives and the administrative polygons. Files remain in the local cache.

```sh
.venv/bin/python fetch.py
.venv/bin/python other_cases.py
```

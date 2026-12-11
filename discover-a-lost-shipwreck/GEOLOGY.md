# What happens when we check the seabed geology?

**Two promising features off Kerry fall on small areas classified as rock.** Both have strong backscatter and pronounced relief. Many nearby features run the same way. A larger-scale map shows soft sediment in this area, illustrating how the scale and purpose of a map can affect site interpretation.

![Four equally scaled relief windows and height profiles](results/signatures.png)

From left to right, a named reference, the [unidentified mapped wreck](NAVIGATION.md) and two unlisted features. Heights are relative to a plane fitted 95–175 m from the component centre. The plots use bilinear sampling along the estimated long axis, with no geographic axes. The dotted lines mark the central strip used for the profiles. These heights differ from the detector's local filter. Data from [INFOMAR](https://www.infomar.ie/data), GSI and Marine Institute, CC BY 4.0.

## Regional screening

Start with the [unlisted screen](STEAM.md), then keep up to the original first 40 proposals per survey, length ≥20 m, peak local relief ≥1.4 m, depth ≥7 m, aspect ratio ≥1.5 and valid fraction ≥0.9. Rank by original score divided by the square root of one plus the log of the product of the counts within 200 and 500 m. The selection is exploratory and deliberately favours isolated relief.

Intersect feature centres with the [Irish Shelf Seabed Geomorphological Map v2023, Arosio et al., Marine Institute, CC BY 4.0](https://data.gov.ie/dataset/irish-shelf-seabed-geomorphological-map-v2023). Count a mapped context if the centre is in a bedrock substrate polygon, a Solid Earth polygon, a ridge field, or a marine or glacial landform polygon. Categories overlap and do not imply the precise object was classified. Areas without a label may have no map coverage.

| Group | Components | Bedrock substrate | Ridge field | Any selected context |
|---|---:|---:|---:|---:|
| First 75 legs | 857 | 449 | 70 | 541 |
| 58 finer coastal products | 585 | 378 | 3 | 390 |
| 39 Keary and Mallet products | 370 | 137 | 5 | 143 |
| **All unlisted in this screen** | **1,812** | **964** | **78** | **1,074** |
| All GSI wreck points for comparison | 608 | 35 | 162 | 229 |

The two leading unlisted returns from the [earlier CE20_02 analysis](README.md) are both in a mapped ridge field. The leading unlisted CV07_02 return is on mapped bedrock. In contrast, Kerry A and B are in a broad area of thick postglacial soft sediment. This joins different products that may share underlying data. The regional context is unsuitable as an automatic rejection rule, especially given the 229 known wrecks within the selected classes.

## A finer map for Kerry

I examined eight conspicuous returns in the Kerry sheet of CE04_05. Use the [INFOMAR Seabed Substrate layer](https://infomar.marine.ie/arcgis/rest/services/INFOMAR/SeabedClassification/MapServer/0), requesting 10 m display pixels across a 40 km square. Match exact RGBA values in the service legend. Ignore unresolved colours at boundaries. **All eight centres display as rock**. Seven have under 5% rock pixels within the surrounding 270 m square. At the two leading features most surrounding pixels display as sand.

| Quantity | Kerry A | Kerry B |
|---|---:|---:|
| Component length × width | 106.6 × 21.5 m | 103.7 × 24.0 m |
| Peak high-pass relief | 4.45 m | 6.06 m |
| Central minus ring 98th percentile of backscatter | +15.75 | +12.44 |
| Surrounding pixels showing rock | 1.92% | 1.10% |
| Nearby elongated components aligned within 15° | 11 of 13 | 112 of 166 |

The contrast compares the central 25 m with a 100–160 m annulus in the original backscatter mosaic. The alignment comparison includes features 10–2,000 m away on the same sheet, in 60–90 m depth, over 20 m long with aspect ≥1.8 and relief ≥1.2 m. The alignment counts are descriptive. Fragments of a ridge can contribute several components.

For context, check GSI records in the Kerry square, a square around the mapped *Vedamore* candidate, and three further non-overlapping squares chosen for high GSI counts. Of 115 records, nine have no readable category. **3 of 106** with a category display as rock, one with less than 5% rock nearby. This is a convenience sample. The [INFOMAR classification tutorial](https://www.infomar.ie/sites/default/files/pdfs/SeabedClassificationTutorial_0.pdf#page=2) explains the role of backscatter. Hard returns can influence the interpretation of the substrate, so the rock label is not independent evidence and cannot exclude a wreck. Together with the alignment counts it weakens both leads.

## Reproduction

Use the [main environment](README.md). For the two detailed comparisons and the figure, run the following commands. The map requests are spaced by at least 80 seconds. The script logs the live raster hashes. A failed vector export was replaced by the public rendered map, which limits the precision of the classification.

```sh
.venv/bin/python regional.py CE04_05 MAL21_01 CV13_02
.venv/bin/python substrate.py
.venv/bin/python -m pip install --no-cache-dir matplotlib==3.11.2
.venv/bin/python signatures.py
```

The full screen needs the [172 survey cache](SHELF.md). Allow about 820 MB of additional space for the map archive and its nested shapefile ZIP.

```sh
.venv/bin/python rebuild.py all
.venv/bin/python geology.py all
```

Expected map archive SHA-256 is `4ce3999d5edbab11d483752e18c34416689a276cd454da08358726fdc92a9aa2`. The Kerry backscatter hash is listed in the [steamship comparison](STEAM.md). The local raster and vector data should stay out of version control.

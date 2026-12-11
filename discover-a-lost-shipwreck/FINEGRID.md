# Does the strongest unlisted peak survive a finer grid?

The relief does, but its shape is much less persuasive at 2 m spacing. I examined the five highest-scoring detections in TC23_02, including one within 100 m of an inventory point. The other four look compact in the finer data. I find no new defensible wreck here.

## Test

* Rank positive-relief components in the nominal 5 m public product with [the original detector](scan.py). Check against GSI, NMS and UKHO after ranking. The [survey report](https://gsi.geodata.gov.ie/downloads/Marine/SurveyReports/TC/TC23_02_INFOMAR_Survey_Report.pdf#page=58) also records one detailed wreck investigation.
* Stream the finer XYZ export directly out of its archive. It holds **428,287,678** rows. Convert horizontal positions to UTM 29N. Within 200 m of each feature, subtract depth from a plane fitted to the 75–150 m annulus. Retain points raised by more than a metre inside 50 m and fit a minimum-area rectangle, adding a cell to each span. Measure both peak and minimum plane-relative height within 50 m.
* Sample the backscatter product by nearest neighbour at 2.5 m spacing. Compare the 98th percentile inside 22 m with that in a 65–150 m ring. Also compare the lower tails, reversing the subtraction. These are descriptive differences in the product's numeric units. Swath geometry, seabed material, mosaic seams and offsets all matter.

## Measurements

| Metric | One listed control | Four unmatched peaks, range |
|---|---:|---:|
| Peak relative height | 6.38 m | 5.67–7.90 m |
| Minimum relative height | −2.55 m | −0.54 to −0.03 m |
| Long to short side | 2.63 | 1.06–1.51 |
| Upper-tail backscatter difference | +12.31 | −6.44 to +0.73 |
| Lower-tail contrast | 3.12 | 2.19–6.59 |

The control has an elongated shape and a pronounced depression nearby. The unmatched features lack that combination. Some show a substantial lower-tail return, but a dark patch can have many causes. The coarse and fine exports derive from the same survey. Persistence across those products is weaker than an observation on an independent pass. A single control also cannot establish a general threshold. See the [numerical table](results/finegrid.csv).

## Reproduce

Use an empty cache with the [main Python environment](README.md) and Info-ZIP with Deflate64 support. Allow about 5 GB of downloads and 10 GB of peak disk usage. The script streams a 13.26 GB text member without saving the decompressed file. The inputs are [INFOMAR](https://www.infomar.ie/data) exports from Geological Survey Ireland and the Marine Institute.

```sh
.venv/bin/python fetch.py
.venv/bin/python test_fetch.py
.venv/bin/python finegrid.py
```

| Product | SHA-256 |
|---|---|
| TC23_02 depth GeoTIFF ZIP | `3e9c05c2847042c2722c0b6c7c62111783cc6cb01b77422c3aed71633912e740` |
| TC23_02 XYZ ZIP | `5a9ebfad8badd03c4fdf7740a2a36e774bfb5e9dd90e7019de2834cb4dc28634` |
| TC23_02 backscatter ZIP | `fa9dd67dbeec4b8c437ab1476752803a1db31d88dae51660dfd436a9992ee03e` |

# Could this be the SS *Vedamore*?

A 1917 telegram puts a British steamer near two Irish lighthouses. A 2021 sonar survey shows a wreck with no name. **If the captain was using magnetic north, the two bearings cross 2.81 km from that wreck.** Its identity remains open.

## The wreck in the image

[INFOMAR](https://data.gov.ie/dataset/infomar-shipwrecks) had already mapped this site. Its recorded length is close to *Vedamore*’s, but the site is wider. The survey shows separate raised areas. Debris could account for some of that span.

![The INFOMAR catalogue image beside a depth survey. The highest point rises 6.58 metres above the surrounding seabed.](results/vedamore-sonar.png)

## The clue in the captain’s account

A [U.S. diplomatic telegram dated 13 February 1917](https://history.state.gov/historicaldocuments/frus1917Supp01v01/d132) summarizes the captain’s account of where the ship was on the morning of 7 February.

> 20 miles south Bull Rock, 20 miles west Fastnet

Plot **20 nautical miles** from each light using true north and the two endpoints land **18.44 km apart**. The [historical magnetic field model](https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field) puts compass north about 19° west of true north there that morning. Apply that correction and the gap shrinks to **1.26 km**.

![Two plots show how the same directions come into closer agreement under the 1917 magnetic field model.](results/vedamore-bearings.png)

The **1.26 km** measures how closely the two estimates agree. To get the **2.81 km** figure, extend the two magnetic bearings until they cross, then measure from that crossing to the unnamed wreck. The telegram leaves both the unit of distance and the compass convention unspecified.

## Why the name is still a question

The [UK Hydrographic Office](https://www.admiralty.co.uk/access-data/marine-data) records that salvagers recovered the copper cargo and left wreckage behind. A 1953 position is 1.49 km from this site. A 1969 account puts the salvage 19.35 km away. A later search failed to locate the wreck in 1985.

![The four historical positions disagree, and the 1986 entry describes an unsuccessful search the previous autumn.](results/vedamore-archive.png)

The [original shortlist](HISTORY.md) already used size and proximity. An original salvage log describing the wreck’s depth or distinctive structure could help test the identification independently.

### Check the work

[Compass calculation](NAVIGATION.md) · [Seabed measurements](SEABED.md) · [Salvage records](SALVAGE.md) · [Comparison with 31 other wartime losses](CALIBRATION.md)

<details>
<summary>Reproduce the calculations and figures</summary>

From this folder, with Python 3.13 and the [archive support described in the README](README.md), run the following commands. The figures omit site coordinates. Keep the downloaded geospatial data local.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --no-cache-dir -r requirements.txt matplotlib==3.11.2
.venv/bin/python fetch.py MAL21_01
.venv/bin/python navigation.py
.venv/bin/python vedamore_figures.py
```

The [figure script](vedamore_figures.py) checks the archived preview against its original checksum and verifies the reported measurements before rendering. The results use public survey releases available at the time of analysis. Source updates can change the output.

</details>

**Image and data credits.** The sonar image is a cropped detail of the INFOMAR shipwreck catalogue. The adjacent relief plot uses the MAL21_01 survey. Contains Irish Public Sector Data from [Geological Survey Ireland and the Marine Institute](https://www.infomar.ie/data), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Survey notes contain UK Hydrographic Office public sector information, Crown copyright 2026, licensed under the [Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/). For historical research only.

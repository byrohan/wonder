# Matching unlisted relief to historical steamship losses

The highest-ranked pairing in the initial 75 surveys is a broad seabed high near the reported loss of *Cambria*. I would **not** identify this with the ship. A random rearrangement of historical sizes often gives an equally good match somewhere in this search. The feature is also nearly four times the nominal beam.

## Search and control

1. Start with the named UKHO “dead” entries selected for the [archival comparison](HISTORY.md). Select the exact type “steam ship” with usable historic positions. This leaves 243 records and 454 mentions. Some are only filing positions.
2. Take the first 75 survey legs and keep features with valid fraction ≥0.8, depth ≥4 m, local relief ≥0.9 m, length ≥12 m, detector score ≥4 and distance over 200 m from every point inventory. This leaves 26,363 components.
3. Pair a component with a steamship if any of its positions are within 5 km. Keep only the shortest distance per component and ship. This yields 98 pairs from five records. Multiple surveys can cover one site.
4. Let D be the absolute log ratio of component length to vessel length plus half the absolute log ratio of their widths. Use 0.3 for the width term before halving if beam is missing. Multiply the original score by exp(−D/0.65). Divide by (1 + metres/1,200) and by the square root of (1 + log of the product of the 200 m and 500 m component counts). Counts include the component itself.
5. Randomly reassign the recorded length and beam together among all 243 records 100,000 times, holding the reports, local features and eligibility fixed. Use one reassignment per vessel in each draw, then take the maximum across all pairs. Repeat within length groups split at 50, 80, 110 and 150 m.

| Size assignment | Median maximum | 95th percentile | Fraction at least as high as observed 1.6671 |
|---|---:|---:|---:|
| All records | 1.2617 | 2.2128 | 27.247% |
| Within length groups | 1.6078 | 2.3527 | 39.469% |

The rules were developed while inspecting the data. These are sensitivity checks for size agreement under a fixed set of pairings, without a correction for trying different methods. They cannot establish either the identity of a wreck or the frequency of wrecks among the features.

## Why the leading result falls short

The [Donegal County Council account, p. 15](https://www.donegalculture.ie/media/olrdit4e/malin-head-booklet-pdf.pdf#page=15) describes the passenger liner's loss on rocks in 1870. The feature is 1.48 km from a historical position. A nearby National Monuments Service record cites UKHO as its position source, so those two entries are not independent fixes. The 105.8 × 42.3 m component compares with 99.1 × 10.7 m for the vessel.

Two 2004 [INFOMAR](https://www.infomar.ie/data) files display similar topography. Re-centre the two depth windows on their nearest cells and sample each at 10 m spacing. Within 160 m, elevation correlation is 0.979 and RMS difference 0.263 m. At 60 m they are 0.961 and 0.610 m. The sheets may reuse the same soundings. Their actual cells are 10.58 and 11.49 m across, approximately an entire ship beam. The second sheet exceeds the original detector's cell-size limit and is used here only for comparison. The 20 m backscatter sheet is coarser still. Its central and reference 98th percentiles are −10.79 and −12.05. No backscatter sheet in the other archive covers the centre.

The [CE04_02 report, p. 34](https://gsi.geodata.gov.ie/downloads/Marine/SurveyReports/CE/CE04_02_Report.pdf#page=34) and [CE04_05 report, p. 37](https://gsi.geodata.gov.ie/downloads/Marine/SurveyReports/CE/CE04_05_Report.pdf#page=37) discuss nine and four wrecks respectively and qualify how thoroughly returns could be verified. I could not establish novelty or distinguish this feature from nearby rocky relief. I have omitted its location.

## Run

After setting up the [environment](README.md), allow at least 75 minutes for the full baseline. The last script uses the already cached CE04_05 depth detections and downloads three additional archives.

```sh
.venv/bin/python rebuild.py initial
.venv/bin/python steam.py initial
.venv/bin/python shoal.py
```

For the local comparison alone, run `regional.py CE04_05` followed by `shoal.py`. The additional input SHA-256 values are below.

| Product | SHA-256 |
|---|---|
| CE04_02 depth | `14be4b40730bf13836fd9b3de3ae9a40c41116b113d4730a04c81efb5cf4e825` |
| CE04_02 backscatter | `a79b9817f52de384c615839299e2931f99ab6d7fd258c6aaeca26281c7c0e7d2` |
| CE04_05 backscatter | `f0807fc68cb57836b4f4c57400d73fd76ded805becb18627e5cadffda00d0b6b` |

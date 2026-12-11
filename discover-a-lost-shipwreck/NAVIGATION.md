# Can the two 1917 descriptions of the loss of *Vedamore* agree?

**Yes, under a particular reading of the master's account.** Projecting 20 nautical miles from each of two lights gives positions 18.44 km apart when the compass directions are taken as true. Allow for the local magnetic field in February 1917 and they agree to **1.26 km**. This tests the account without using any modern wreck positions. The association with one specific mapped wreck remains unconfirmed.

## Inputs

* [US diplomatic cable of 13 February 1917](https://history.state.gov/historicaldocuments/frus1917Supp01v01/d132), FRUS 1917, supplement 1, volume 1, document 132. In the consul's summary of a master's affidavit, the position on the morning of 7 February is given as “20 miles south Bull Rock, 20 miles west Fastnet”. The ship reportedly sank in five minutes. The cable does not specify how the estimates were made, how much rounding occurred, or which mile and compass convention were used.
* [Commissioners of Irish Lights, AIS 2019, p. 2](https://www.irishlights.ie/media/53364/AIS-2019.pdf#page=2), entries 37 and 45. Use modern light coordinates as proxies. No assumption of sighting both lights is required. These could have been estimated chart references.
* [NOAA/NCEI, International Geomagnetic Reference Field](https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field), [14th generation coefficients](https://www.ngdc.noaa.gov/IAGA/vmod/coeffs/igrf14coeffs.txt), SHA-256 `8f8d88403028fc4ee92c4f38d97b46e0a87e2cfc496045b43c9e26c1d6b0903c`. Interpolate between 1915 and 1920. The model estimates the large-scale field. It cannot recover the deviation of a particular ship's compass or prove the convention in use.

## Test without a wreck position

Take west and south as 270° and 180°. For magnetic directions, add the modelled east-positive declination to get a true azimuth. At the two lights this gives corrections of −19.31° and −19.73°. A second implementation computes the numerical gradient of the spherical harmonic potential, using 20 m geodesic offsets. It agrees with ppigrf to 0.001° at both lights. The implementations use the same field model.

Use WGS84 geodesics. Measure the separation of the endpoints and their midpoint in UTM 29N. Independently solve for the intersection of the two directions without imposing either range. The mean of two endpoint coordinates and the intersection of two rays are different estimators.

| Convention | Gap with nautical miles | Gap with statute miles | Distances along rays at intersection, nautical miles |
|---|---:|---:|---:|
| True | 18.436 km | 18.992 km | 26.24 and 12.30 |
| Magnetic | 1.264 km | 8.028 km | 20.64 and 20.25 |

The best common rotation fitted to the two nominal nautical-mile positions is −20.06°. This comparison uses the same report twice. The estimate of the field comes from an external model. The close fit motivates a magnetic reading but broad compass sectors, coarse rounding or a shared dead-reckoning error could also explain the text.

## Compare to the historical shortlist

The [earlier archival screen](HISTORY.md) produced an unnamed 140 × 20 m surveyed footprint against hull particulars of 136.6 × 14.6 m. Length agrees much better than width. The modern site lies 3.43 km from the magnetic nautical-mile midpoint. The next nearest GSI wreck is 10.14 km from the midpoint. Using rays instead gives 2.81 km from the site, or 3.05 km with reciprocal bearings measured at the vessel. The two implied distances to the lights are 21.90 and 21.16 nautical miles. The candidate's RMS angular residual is 2.87° under the magnetic reading and 19.15° under the true reading.

There is a closer unnamed contact in the UK Hydrographic Office data, 3.13 km from the magnetic midpoint. Its historic description does not establish whether it is a separate object. UKHO's four *Vedamore* references in chronological record order are 1.49, 19.34, 3.88 and 2.85 km from the candidate. The 1969 account confirms the salvaged vessel's identity but gives the most discrepant position. A later negative search matters. The [Naval-History.net compilation for 7 February](https://www.naval-history.net/WW1NavyBritishShips-Locations10AttackedMNDate1917.htm) gives 20 miles west for this loss. The adjacent 38-mile entry is for *California*. Published accounts may descend from the same report.

## Rounding sensitivity

For each row, draw 100,000 replicates (seed 19170207) with independent uniform deviations from each direction and each distance, plus a common angular error applied to both directions. Use the same draws for true and magnetic comparisons. No fitted error distribution is assumed. Each cell below reports the fraction of **midpoints within 5 km** of the candidate. The last column uses all 608 GSI sites, including named wrecks.

| Direction ± | Nautical miles ± | Common ± | True | Magnetic | Candidate closest in GSI under magnetic reading |
|---:|---:|---:|---:|---:|---:|
| 5.625° | 2.5 | 0° | 0.14% | 73.64% | 97.91% |
| 11.25° | 2.5 | 3° | 3.29% | 56.97% | 89.44% |
| 22.5° | 5 | 5° | 10.87% | 27.90% | 66.00% |
| 45° | 5 | 5° | 8.97% | 10.68% | 37.84% |

Coarse rounding largely erases the apparent advantage. None of these percentages estimates the probability of identity. The inventory is incomplete, the original historical screen used proximity, and this case was investigated after seeing its high rank. The source of earlier reported positions is uncertain. The next useful discriminator would be a salvage log with depth, survey method and diagnostic structural observations.

## Reproduction

Run from this folder with the [README environment](README.md). This requires the baseline inventory files and a small NOAA text file. Coordinates remain in the local cache. The script outputs comparison tables.

```sh
.venv/bin/python fetch.py
.venv/bin/python navigation.py
```

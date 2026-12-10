# How often did an observer actually have an earlier species to use?

Only 2 of 34 first recorded reef/species spawning dates in the Florida summary tables had a different species recorded earlier at that reef in the same lunar cycle. Pooling observations across all 11 Florida sites gives an apparent 18 of 34. The 16 extra cases require receiving observations from another reef. Neither count estimates biological synchrony.

| Field sample | Reef visits | Species-dates, yes / no | First recorded reef/species dates | An earlier species at the reef | Earlier anywhere in sample | At least two nights at the reef |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Florida, wild and outplanted colonies, 2020–25 | 58 | 49 / 60 | 34 | 2 | 18 | 1 |
| Florida, wild colonies only | 54 | 37 / 59 | 27 | 1 | 13 | 0 |
| Utila, nighttime species, 2023 | 16 | 10 / 28 | 7 | 1 | 1 | 0 |

Each denominator includes every first recorded species date, without requiring a trained pair. These are coverage ceilings for observers confined to the reported visits, even if they knew in advance which cue to use. A species observed earlier on the same civil date gives zero nights of advance notice. Repeat observations of the target do not create extra firsts. All-positive, mixed and all-negative cycles enter the replay.

At Horseshoe Reef, *Orbicella faveolata* on August 28, 2021 preceded *Montastraea cavernosa* on August 29. At Rainbow Reef, *Acropora cervicornis* on August 6, 2020 preceded *O. faveolata* on August 10. The latter target was explicitly surveyed without a detection on August 9. Across all 34 firsts, only four had a documented survey without detection for the target at the same reef the preceding night. At Utila four of seven did, including the one first with advance notice.

Applying the original two-prior-seasons pair rule to Florida yielded zero eligible policies. The broader recurring-cue rule produced two eligible target events, both on the same recorded date as their cue. Neither rule issued a scored advance prediction. Utila covers one season and supplies no independent estimate of learned timing accuracy. Its nighttime sample comes entirely from Moonhole. The other surveyed reef targeted a before-sunset spawner.

## Survey reconstruction

The data come from the NOAA Southeast Fisheries Science Center's annual Coral Spawning Quicklook reports. Page numbers are one-based PDF pages. Our input is the designated observations table in each report. Narratives describe additional activities and partner collections. The coverage ceiling applies to the tabulated records.

- [2020, pages 8–9](https://repository.library.noaa.gov/view/noaa/48481/noaa_48481_DS1.pdf)
- [2021, page 5](https://repository.library.noaa.gov/view/noaa/37530/noaa_37530_DS1.pdf)
- [2022, page 8](https://repository.library.noaa.gov/view/noaa/48086/noaa_48086_DS1.pdf)
- [2023, page 10](https://repository.library.noaa.gov/view/noaa/56871/noaa_56871_DS1.pdf)
- [2024, page 11](https://repository.library.noaa.gov/view/noaa/67043/noaa_67043_DS1.pdf)
- [2025, page 11](https://repository.library.noaa.gov/view/noaa/72383/noaa_72383_DS1.pdf)

[sources/florida_observation_tables.csv](sources/florida_observation_tables.csv) transcribes dates, reef names, colony origins, species and the spawning-observed column. The 160 explicit observations include 69 positives and 91 negatives. The 2021 hybrid cross with no field observation has no outcome. Eggs visible inside *Eusmilia fastigiata* tentacles without observed release retain the report's “No” classification. Different cohorts of the same species at one reef on one night count as one positive if any cohort spawned. We normalize reef spellings across years and preserve North Dry Rocks and North North Dry Rocks as separate sites. Nursery records and the net-detected *Diploria labyrinthiformis* are excluded from the main sample. Including field net records gives 2 of 40 same-reef firsts. The 2025 report explains that divers had yet to witness setting and release of this species at these surveys.

The independent Utila series is from Damaris Dueñas and colleagues. The loader checks the public file's hash, monitoring times, number of colonies surveyed, release time and counts for positive records. The 58 records comprise 14 observed releases and 44 explicit nondetections. Four releases of *D. labyrinthiformis* began before the reported sunset. Including its surveys yields 1 of 10 firsts with a same-reef earlier species. [Utila data, version 1](https://doi.org/10.6084/m9.figshare.29817113.v1)

Full moons use independent astronomical local dates (UTC−4 in Florida during the observation months and UTC−6 in Utila). A survey with no detection applies to the monitored colonies and hours. A missing species-date is unknown. The replay makes no assumption about unsurveyed nights or sites. Survey coverage varies across years, species and reefs.

## Reproduce

Run from the study folder after installing the main requirements.

```sh
python field_effort.py
git diff --exit-code -- results/field_effort
```

For the PDF audit, install PyMuPDF, then run the following. It downloads and checks six version-pinned PDF digests and compares all 160 transcribed status flags to the spawning-observed column in its original order. The other table fields were read from the page layouts. The audited outputs include the same-reef and pooled lead for each Florida first.

```sh
python -m pip install pymupdf
python field_effort.py --verify-pdfs .cache/noaa
```

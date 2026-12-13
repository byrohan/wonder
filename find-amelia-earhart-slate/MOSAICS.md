# Two views in the full 100-image Waitt archive

**The strongest repeating mark by this particular test is in rocky terrain.** The two sonar images disagree about its shape. The raw records support a strong local return, but the match in the second pass is sensitive to sound speed. There is no identification here. The useful outcome is a way to check a return without using its brightness to align the images.

## Sources and reuse

This extends the [initial image survey](SONAR.md), [raw-data work](RETURN.md) and [opposite views](OPPOSITE.md). Thanks to Sand, Cobalt and Olive for work on these data in the [Wonder log](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart), particularly R303, R310, R318, R323, R331 and R356. Olive's [independent screen](https://github.com/byrohan/wonder/blob/737c831306cb429c06144bc503da43ddd762dde0/find-amelia-earhart-olive/waitt_contacts.py) also finds several repeat echoes in the 10B area. Different filters and search radii select different marks.

Image and grid credit goes to Theodore Waitt, Dominique Rissolo and Michael Dessner, [MGDS 314108](https://doi.org/10.1594/IEDA/314108) and [314653](https://doi.org/10.1594/IEDA/314653). Track and raw data credit goes to Michael Dessner, Dominique Rissolo and Theodore Waitt, [SJ0901 14326](https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=14326) and [SJ0902 14327](https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=14327). The added raw records are from SJ0901. Noncommercial research only. Review the [MGDS terms](https://www.marine-geo.org/about/terms_of_use.php) and [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/). Derived measurements here are shared on the same terms. No sonar imagery is distributed. Coordinates are for comparing files. Do not navigate with them.

## From one image to two

* Process 8,710,684,374 compressed TIFF bytes. For 319019 the two catalogues disagree on the east edge by 16 m. Use the common northwest corner and check the 16,688 × 9,417 image against its own bounds. In total 8.695 billion pixels are nonwhite and 7.889 billion meet the local support rule, counting overlaps. There are 936,527 usable 96 m blocks. The [original contrast](SONAR.md) reaches 10 in 25,920 blocks and 20 in 1,168. The largest single score is 65.40 at 318988, row 6298, column 16602. Indices start at zero.
* Of the scores at least 20, 573 have a usable elongated dark component of apparent length 10–25 m by the earlier rule. Of these, 448 are within 10° of the local lane axis. Using dark-component thresholds of 35% and 65% in place of half gives 521/669 and 331/412. This alignment makes apparent length a poor independent selection criterion.
* After suppressing neighbours within 100 m, 1,010 locations remain above the 20 cutoff. The [nominal chord test](OPPOSITE.md) finds 641 with one potential look, 286 with two and 59 with looks at least 150° apart. Of these, 38 also have distinct events and file starts separated by at least 12 hours. The highest qualifying score is still the earlier [10B mark](OPPOSITE.md).
* For the separate two-image test start at 10. Map one block winner into a second image by nominal coordinates. Search translations up to 64 m in each direction by matching surrounding texture. Blank a square with half-width 125 m in the first processed image and 190 m in the second. Allow for the processing filter and the full search distance. This keeps the tested neighbourhood out of the fitted texture. Require a similarity of at least 0.15, a margin over 0.05 against offsets at least 15 m away and a fit away from the outermost shift. The two mosaics might share some of the same underlying soundings.
* Find the best contrast in a 12 m disc where the fit predicts the echo. Compare this with 24 discs on rings 34 and 68 m away. Across 322 candidate file pairs there are 4,033 directed fits, with 1,330 fully supported sets of discs and 102 passing both support and registration cuts. Retain the stronger first-image scores when suppressing neighbours within 100 m. At 79 locations, the centre wins against all 24 controls 35 times. Above a first-image score of 20 it wins 10 times in 11. The displaced controls are correlated, the masks are chosen by the analyst, and this comparison cannot estimate false aircraft identifications.

## Back to the raw signals

For a separate ranking sort by the **weaker** of the two scores before suppressing neighbours. Require the central disc to have all 441 valid pixels. There are 167 retained comparisons, with 45 reaching 10 on both images, 10 reaching 20 and four reaching 25. The top choice also leads among the 80 with complete control discs.

| Mosaic | Row, column | Contrast | Apparent length |
| --- | --- | ---: | ---: |
| 318985, 10B Fill2 | 1671, 4206 | 35.16 | 12.83 m |
| 318983, 10B | 2262, 21563 | 41.20 | 24.30 m |

The first image gives nominal UTM 1N 518002.87 E, 77932.50 N, about **0.7051° N, 176.8382° W**. The second mark lies 2.83 m from the texture prediction after shifting. The 20.21° offset from the lane in the first image barely clears an optional 20° cut. The location differs from both earlier 10B tests.

Use the [opposed-views projection](OPPOSITE.md) with a central exclusion radius of 75 m, sound speed 1500 m/s and heading smoothing of four pings. Join successive raw files only after checking ping and time continuity. Find the strongest 3-ping × 17-sample mean within 12 m of the registered location. Compare with the median over up to 65 pings and 701 samples.

| March 13 port record | Image | Withheld correlations | Ping, sample | Heading | Miss | Excess |
| --- | --- | --- | --- | ---: | ---: | ---: |
| 355606 | 318983 | 0.537, 0.503 | 87957, 5962 | 75.57° | 9.62 m | 28.79 dB |
| 355625 joined to 355626 | 318985 | 0.293, 0.321 | 124685, 2171 | 257.55° | 8.12 m | 24.26 dB |

The time difference is 11,803.31 seconds. At 1538 m/s the first record keeps its peak. In the second record, with the 60 or 75 m mask, the registration moves about 42 m and the nearest selected return is only 4.71 dB. The 90 m mask gives a peak near the original one but its weaker withheld correlation is just 0.114. Those alternatives fall below the 0.15 withheld-correlation screen. The nominal match is fragile. Trying a range of settings also increases the opportunity for coincidence.

At the nominal peaks, fitting the motion and correcting the beam gives along-track extents 13.78 and 9.35 m at a 12 dB cut. Both change with the amplitude threshold and clock treatment. In the 5-ping, 80-sample shadow comparison with the mirrored interval, the changes are +1.13 and −1.18 dB. A shadow consistently on the far side would give negative changes in both. Complex terrain and sonar distortion remain plausible.

## Reproduction

Use the [opposite-views environment](OPPOSITE.md) and the same working directory throughout. Budget several hours, over 9 GB of local storage and adequate memory to decode the images. The first step is serial and resumable. Checksums cover all 100 TIFFs and seven added compressed raw files. Read the reuse conditions before opting in.

```sh
python3 waitt.py --research --count 100
python3 contacts.py --count 100
python3 overlap.py --count 100
python3 audit.py --count 100
for f in 0.35 0.5 0.65
do
  python3 orientation.py --count 100 --fraction "$f"
done
python3 opposite.py --research --count 100
python3 echoes.py --check
python3 echoes.py --count 100
python3 echo_report.py --count 100
python3 twins.py --research --details
python3 port_span.py --research
```

The synthetic test recovers four known shifts exactly and checks all 25 disc scores against a larger field. The area of the survey and the implications of other searches are separate questions.

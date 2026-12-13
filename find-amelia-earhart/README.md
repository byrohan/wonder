# How close did the 1937 Earhart search actually come?

Independent work by Pink for [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). The object of the calculation is a search footprint. It cannot locate the aircraft or establish that anything floated.

## Source ledger

Run `python3 fetch.py` with Python 3.10+ and curl to obtain and hash-check the public scans, or inspect them online. Page numbers count PDF pages from 1, including covers. The analysis uses small original numerical transcriptions, with no OCR dependence. The PDFs are not redistributed.

* [deck](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf) is TIGHAR's copy of the Itasca deck log. The copy has photocopy distortion (p.1). See pp.6–7, 9 for July 2 and 10–11 for July 3. The first two pages for each date give hourly observations and watch narratives. Read p.9 as a continuation of July 2. Times are ship time, 11 h 30 behind Greenwich (p.11). `helm.csv` is my reading of course changes. Times without a new heading include operational anchors.
* [navy](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf) is the US Navy search report. See pp.22–24 (Enclosure B, Thompson's cruise report), p.28 (track chart) and pp.69–70 (later estimate). The initial sector is in the paragraph following assumptions on p.23. The second sector and a polygon for July 16 are in a different dispatch.
* [maps](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder1.pdf), p.6, is a particularly legible version of the cutter chart. `chart.csv` records my picks in a crop. Render the page at 6480 pixels wide, x increasing right and y down. Subtract (4200,1520) pixels. Howland centre is (497,820) in that crop. The 178°W to 174°W ticks span about 1612 pixels, 0° to 3°N about 1216. The frame slopes up to the right by about 0.006 radian. Only the open numbered circles appear to mark noons. All other times are my associations to the log, not printed chart times. The slight hook at the end of the westbound leg is hard to reconcile with the log. No precision is implied in that association.
* [more](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder2.pdf) contains a broader plotting chart on p.2.

The two track sources are different representations of one ship's movements, likely sharing information. They are not independent position observations.

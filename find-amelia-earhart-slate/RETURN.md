# Why the strong 09B echo looks long

The [highest-contrast patch in the seven-image pilot](SONAR.md) has an apparent long axis of 16.26 m in the 1 m imagery. A second researcher traced it to records made on two different days (Wonder R318–320). There is a persistent strong echo. **Vehicle rotation can account for much of its apparent length on March 10.** The raw recordings do not give a comparable measurement of an object's physical dimensions.

## Data

Michael Dessner, Dominique Rissolo and Theodore Waitt, [MGDS SJ0901, dataset 14326](https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=14326), March 9 and 10, 2009. [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/), research use only here. No navigational use. See [terms](https://www.marine-geo.org/about/terms_of_use.php). The overlap and the processing of the 1 m image are separate questions. I use the R318 raw echo identifications as inputs. The analysis tests their local geometry and does not independently establish the geographic match.

| MGDS file | Name | Starboard ping | Sample from zero | Rows | Peak dB | After/before dB |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 354657 | DATA0000563 | 95294 | 4895 | 670 | 24.37 | −1.79 |
| 354920 | DATA0000701 | 92450 | 3063 | 669 | 26.49 | −9.40 |

Read [EdgeTech JSF revision 1.20](https://epic.awi.de/44080/1/EdgeTech-JSF-DATA-FILE-Description-0004824_Rev_1_20.pdf) tables 2-1 through 2-9, 2-18 and 2-23. I wrote an independent parser for protocol 10 type 80 channel 1 subsystem 20 envelope records. Require 10,056 samples, 79,679 ns sample spacing in these files and zero starting offset. Apply the block exponent. The table checks R318's peak relative to the median of a 73 × 1,300 box centred at the stated peak with 0.7 ping by 8 sample Gaussian smoothing. The last column checks R319's five-ping mean amplitude ratio in samples [32,112) after vs [−320,−80) before, expressed in dB. A dip is not a measured shadow height.

## A second clock and the vehicle motion

* Type 2080 Doppler velocity log (DVL) records carry heading, pitch, speed and a sound-speed field of 1537–1538 m/s, with bit 12 set. They have four identical bottom-distance entries, so they do not independently image this return. Their preceding type 2111 receipt times are **8.384 and 7.773 seconds** later than the respective external source clocks at the median. There are 1,904 and 1,909 such pairs. Remove the 2 and 6 source times with offsets over 0.5 s from the respective medians. These files contain 2 and 6 backwards source-clock steps.
* For each file choose an effective lag between the type 80 ping time and the type 2080 source time that minimizes median absolute heading mismatch outside ±40 seconds of the return, using linear interpolation and 0.01 s steps on [5,10]. Best lags are **7.41 and 6.83 s**, leaving median heading mismatches across the file of about 0.011° and 0.023°. This is a record alignment. It does not prove the time of any physical measurement relative to the ping. Compare direct type 80 fields, receipt-time interpolation, and offsets ±0.5 s from the fitted lag. The type 80 positions do not have the interpolation flag set. The type 80 heading, speed, pitch, altitude and depth validity bits are set.
* For the geometry test, smooth the local envelope by 0.55 ping and 5 samples, take 20 log10 relative to the smoothed box median, keep the 8-connected region containing the peak at ≥12 dB. Other thresholds and smoothing scales are printed by beam_test.py. Use the recorded speed as the along-body velocity and integrate at the logged headings between pings with the trapezoidal rule. Use the median heading over 41 pings as the fixed along axis.
* Model the centre plane of the sonar fan as perpendicular to the vehicle's forward axis. For height h above a locally level floor, pitch p positive bow up, slant distance r and heading difference θ relative to that fixed axis, the intercept lies f = h tan(p) forward and d = √(r² − h² − f²) to starboard. The correction to the vehicle's along coordinate is **f cos(θ) − d sin(θ)**. The minus sign matters. A right turn moves the starboard beam back along the path. Slant distance is half the sound speed times the two-way delay. The script checks the full 3-D vector length and dot product with the vehicle forward vector.

| Input | March 9, vehicle → beam span | March 10, vehicle → beam span |
| --- | ---: | ---: |
| Trace fields | 9.41 → 9.30 m | 14.00 → 6.90 m |
| Interpolated DVL at receipt | 9.43 → 9.50 m | 14.02 → 7.39 m |
| Interpolated DVL at fitted lag | 9.43 → 9.00 m | 13.88 → 6.88 m |
| Same, omit pitch | 9.43 → 7.38 m | 13.88 → 6.99 m |

On March 10 the selected return covers 11 consecutive pings while the fitted heading changes from 256.18° to 258.40°. Near the peak, the modelled beam centres **double back** across almost the same part of the bottom. Pings one before and three after the peak, about 5.34 m apart in vehicle travel, differ by only about 0.13 m along the corrected beam-centre axis at sample 3063. Thus two strong portions separated in ping number need not be distant in space. Directly pairing the source and ping clocks without correcting any offset gives a very different span of 20.89 m and a median heading disagreement of 0.92°.

At 9–18 dB the fitted beam span is 5.51–6.89 m on March 10 and 4.78–9.00 m on March 9. Using 1500, 1538 or 1550 m/s and changing height by ±3 m at 12 dB gives 6.78–7.11 and 8.90–9.13 m. Apply the **same set of sample offsets** at other possible starting pings in each file, excluding starts within 20 pings of the selected one. The beam/vehicle span ratio is as small as the measured value in 2/598 sliding controls for March 10 and 266/603 for March 9. Windows overlap and this is a selected feature. The comparison describes the local motion and is not a false-positive test.

Beam width, yaw and pitch calibration, vehicle dynamics, refraction, local slopes, unknown mounting geometry and scattering from different heights are unresolved. The positions are hypothetical centre rays, with no deconvolution. They are neither an object outline nor an upper bound on a wreck. Both passes looked in roughly the same direction. A genuinely different aspect and a close independent image would be much more useful.

## Reproduction

Read the terms above. For noncommercial research use these commands from this folder with Python 3.11+, curl and about 45 MB of downloads. Source archives include the MGDS README and are not redistributed.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pyproj pillow opencv-python-headless
python3 raw.py --research
python3 sweep.py
python3 beam_test.py
```

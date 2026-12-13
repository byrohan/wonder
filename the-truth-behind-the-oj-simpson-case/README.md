# Which clocks can we trust?

A public-record timing study of June 12–13, 1994, for [Wonder](https://wonder-production-053eea4a.up.railway.app/q/the-truth-behind-the-oj-simpson-case). Each experiment separates recorded events from later estimates. These are tests of particular readings and assumptions. They cannot establish who killed Nicole Brown Simpson and Ronald Goldman.

## Run

Use Python 3.10+ with the IANA time zone database, TLS root certificates and internet access. On a Mac with a Python installation missing its certificate bundle, run `export SSL_CERT_FILE=/etc/ssl/cert.pem` first. From this directory run

```sh
python3 -m unittest discover -v
python3 flights.py
```

Scripts fetch only public material, serially, caching it under `.cache/` (or set `TRIAL_CACHE`). A first run downloads about 53 MB. Reruns use local copies. No data files are included. [Jack Walraven's transcript collection](https://walraven.org/simpson/) provides public text, not certified exhibits. Citations use 1-based HTML source line numbers. For example, run `python3 archive.py jul12 4440 4464` to read the pilot's answer in context. Each analysis checks SHA-256 hashes and text landmarks for its manually coded inputs. These checks detect source drift, not transcription errors or mistaken testimony.

## Flight times and the two baggage tags

**The June 12 flight reached the Chicago gate at 05:41 local on June 13.** The greeter gave the scheduled arrival. The captain gave a clock time an hour early in Chicago, although his tentative UTC touchdown reading fits the flight. This distinction matters when reconstructing how long the traveler could have been at the hotel.

I matched the flight numbers and airport pairs read from two separate tags on [March 29, 1995](https://walraven.org/simpson/mar29.html) (lines 4185–4246, 4816–4917) to all matching June rows in the [Data Expo 2009 archive, 1994 file](https://doi.org/10.7910/DVN/HG7NV7/BH5P0X) of US airline performance records. See the [Bureau of Transportation Statistics field descriptions](https://www.transtats.bts.gov/Fields.asp?gnoyr_VQ=FGJ). The program derives local dates from scheduled departure, reported delay and elapsed time, then checks the clocks, scheduled time and arrival delay in all 55 matching rows. Fields from one record are internal checks, not independent observations. Gate departure differs from takeoff, and gate arrival differs from landing.

| American Airlines operation | Local gate departure | Local gate arrival | Scheduled arrival |
|---|---|---|---|
| 668 Los Angeles → Chicago | Jun 12 23:45 | Jun 13 05:41 | 05:34 |
| 668 next night, same route | Jun 13 23:45 | Jun 14 05:43 | 05:34 |
| 1103 Chicago → Los Angeles | Jun 13 10:26 | Jun 13 12:15 | 12:31 |

* [July 12](https://walraven.org/simpson/jul12.html), lines 4410–4463, and [December 11](https://walraven.org/simpson/dec11-96.html), 5966–5972. The pilot identified the June 12 trip and 23:45 departure (06:45 UTC next day). His tentative 10:33 UTC touchdown converts to 05:33 in Chicago, eight minutes before the recorded gate arrival. He gave 04:33 and 04:41 locally. Subtracting six hours from UTC instead of the applicable five would produce precisely this discrepancy. The source does not establish the cause. His log and the airline data could share an underlying source.
* [July 13](https://walraven.org/simpson/jul13.html), 3388–3395 and 3886–3897. The greeter gave 05:34, exactly the scheduled time, and said he had learned the arrival time about five days beforehand. This need not have been a fresh reading of a clock.
* **Date control.** Among the 27 outbound operations in the file, only June 12 has this exact pair of gate clock readings. Allow one minute either way and three dates match. Allow two and eight match, including June 13. This retrospective comparison measures ambiguity, not the probability of identifying a date.
* **Tag control.** Reading the outbound tag literally as June 13 at 23:32 local puts it 1,427 minutes after the June 12 gate departure. The next night's flight leaves 13 minutes after that printed time but reaches Chicago 1,222 minutes **after** the June 13 return tag at 09:21. That fails the same-trip order test. Using June 12 at 23:32 gives 13 minutes to departure and 220 minutes from arrival to the return tag. The tags were on different bags. Neither a correction of the stamped date nor the accuracy of its minute is established. The same 23:45 departure on both days cannot settle the issue. A period airline tag format specification or a scan showing the field labels would help.
* [July 10](https://walraven.org/simpson/jul10.html), 4773–4801. Interpreting the 06:05 Los Angeles call to the Chicago hotel in origin time gives 08:05 in Chicago, **144 minutes after gate arrival**. Subtracting the greeter's approximate ten minutes for bags and seven to ten for driving (July 13, 3491–3495 and 3554–3559) leaves 124–127 minutes for all other activities. That is not observed time in the room. [Simpson's deposition](https://walraven.org/simpson/oj_depo8.html), 4114–4164, describes the hotel arrival time as a guess inferred from the journey.

The flight file contains no passenger or luggage information. It cannot verify boarding by any individual, the time of a check-in, or earlier events in Los Angeles.

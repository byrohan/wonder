# Checking the clocks and store records in the Simpson case

A study of public records and testimony for [Wonder](https://wonder-production-053eea4a.up.railway.app/q/the-truth-behind-the-oj-simpson-case). Each experiment separates recorded events from later estimates. These are tests of particular readings and assumptions. They cannot establish who killed Nicole Brown Simpson and Ronald Goldman.

**Start with the [discrepancy index](DISCREPANCIES.md).** It covers 54 questions, including nine changes within Simpson's accounts, nineteen differences with other witnesses and twenty-six issues elsewhere. Entries 31–42 extend the original 30 with checks of the voicemail service, luggage, car ride and interrupted call. Entries 43–54 examine shoe orders, the Buffalo photographs and the exercise video wardrobe. The order of the kitchen visit is the most consequential unresolved change I found. The index includes benign and uncertain differences. It is a reading guide, not a score. Run `python3 ledger.py` for an integrity check of the index and the linked CITES tables. The research notes below describe the separate checks on scans, audio and carrier data.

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

## A same-account control for the two 22:03 calls

Run `python3 calls.py`. See [the carrier custodian on June 21](https://walraven.org/simpson/jun21.html), HTML lines 2315–2348, 2386–2431, 2444–2517, 2556–2580, 2677–2708. Telephone numbers are unnecessary. I used the durations read from backup records. The charge column rounds up, so two one-minute charges need not occupy two minutes. The witness described a switch timer recording when each call was made. The incomplete second attempt is still a recorded event.

| Displayed time | Actual durations read in order (seconds) | Charged minutes |
|---|---|---|
| 14:18 | 189 | 4 |
| 14:22 | 46, 13 | 1, 1 |
| 14:23 | 87 | 2 |
| 14:24 | 90 | 2 |
| 22:03 | 33, 23 | 1, 1 |

The repeated discussion of 14:24 is counted once. The witness clarifies which entry is under discussion and the question at line 2515 summarizes four afternoon calls following 14:18. This is a reading of testimony, not the original switch output.

**A check independent of the evening pair.** Suppose one account makes serial nonoverlapping calls in the given order. Assume each duration measures occupancy from start to end. Suppose the printed times were end minutes. From the end of the first 14:22 call to the end of the 14:24 call, the next three durations alone require 13 + 87 + 90 = **190 seconds**. Four reported ends can span at most 179 seconds on a whole-second grid (strictly less than 180 in continuous time). An arbitrary common shift of the clock, including nearest-minute display, cannot cure that conflict. It takes at least 6 seconds of independent symmetric tolerance on the stamps, or equivalent changes to durations, order or overlap. Even reducing each duration by three seconds leaves 181 seconds. Dropping any one of the four rows makes the alternative feasible. This tests an interpretation of four rows, without alleging any carrier error.

**If the minute contains the start**, all five afternoon rows fit. The first 14:22 start can be only 00–13 seconds into that minute. A minimum delay between successive calls greater than 11 seconds is inconsistent with the afternoon sequence. This is a limit on a common mandatory delay, not a limit on every individual gap.

Under the same assumptions, on the switch clock, the first evening call starts at **22:03:00–26**, the second starts at **22:03:33–59** and the second ends at **22:03:56–22:04:22**. The possible starts are coupled. There are 378 legal whole-second pairs, with no probability assigned. A five-second minimum gap cuts the latest first start to 22:03:21. A two-second reduction in each duration permits 22:03:28. On a continuous scale the first start is strictly before 22:03:27 for the baseline durations. If the carrier instead rounded the start to nearest minute, shift all three baseline ranges 30 seconds earlier. No absolute clock calibration follows. The records alone do not locate the handset, establish who used it, specify when speech began or imply a journey started on hang-up.

The solver projects all valid start assignments forward and then removes states with no valid completion. Tests use direct enumeration and a separate count over interior states. Taking the billed minute counts as exact elapsed durations fails for both sequences.

## Which parts of the driver's chronology survive a clock correction?

Run `python3 driver.py`. [July 5 preliminary hearing](https://walraven.org/simpson/ph_jul05.html) lines 580–592, 637–655, 1316–1322, 1740–1776, 2090–2145. [March 28 criminal trial](https://walraven.org/simpson/mar28.html) 3851–3974, 4136, 4314–4331, 5668–5683 and 7826–7841. [November 20 civil trial](https://walraven.org/simpson/nov20-96.html) 1114–1322 and 2270–2276. [March 30 stipulation](https://walraven.org/simpson/mar30.html) 627–629. These readings describe the same phone. The stipulation concerns the records in the criminal case and does not automatically validate annotations on the later civil display.

| Event | Start | End | Basis |
|---|---|---|---|
| Page | 22:43:44 | 22:44:24 | Civil display |
| Call to mother | 22:46:30 | 22:48:50 | Start and 140-second duration |
| Unanswered outgoing | 22:49:07 | 22:50:06 | Civil display |
| Missed incoming | 22:50:39 | 22:51:49 | Civil display |
| Answered callback | 22:52:17 | 22:55:12 | Start and 175-second duration, also on civil display |

Four other entries at 22:48:13, 22:48:38, 22:49:27 and 22:49:48 fit inside the two earlier outgoing intervals in pairs. Adding the same integer correction to each attempted-call time preserves those associations only from **−20 to +11 seconds** inclusive under half-open intervals. A one-second tolerance on the intervals expands that to −21 to +12. This checks internal alignment conditional on the proposed pairing. The driver inferred who called. It is not external calibration or caller identification. The 70-second unanswered interval leaves 33 seconds after the previous end and 28 seconds before the next start. It does not measure how long someone was outside.

**The offset cancels.** At the hearing, Park placed his page at about 22:50. He said he read 22:55 while receiving instructions during the callback. The latter need not be the instant of pickup. The elapsed time to that reading is at least the 513 seconds between recorded starts, against a reported five minutes. Even granting a single unknown watch offset, there is a **213-second shortfall**. At least one of the two labels must absorb 106.5 seconds or more of discrepancy if both are treated as readings on that clock. Even ±30 seconds per label leaves 153 seconds. Using the end of the 40-second page instead would reduce the shortfall to 173 seconds. The witness himself was vague about the outgoing time. The hearing's courtroom watch comparison is not a calibration for June 12. He mentioned setting it on the first in connection with the date.

**Cross-check with the tag, only under added assumptions.** Suppose 23:32 refers to the correct outbound night, the tag and phone clocks agree, and the reported 22:55 and 23:35 came from the same watch without recall error. The time from call start to watch reading, plus curb arrival to tag printing, equals the call-to-tag interval minus the watch's 40 minutes. Even allowing 23:32:59 this leaves **42 seconds combined**. Needing 90 seconds would require 48 seconds of additional slack. The civil estimate of 23:30 instead leaves up to 342 seconds. These are sensitivity tests, not stopwatch measurements. The tag date is disputed, arrival was approximate, the watch basis for arrival is uncertain, and even the radio clock could differ. [Grand jury lines 4002–4012](https://walraven.org/simpson/gj_pt2.html) explicitly distinguish an estimated departure. Do not use a fixed watch correction to retime the whole evening.

## Can the driver's callback time date the noises?

Run `python3 driveway.py`. **Two separate timing conflicts** emerge. Only one depends on the driver's phone bill. Neither establishes what made the noises. The [September 26 closing](https://walraven.org/simpson/sep26.html) (1699–1712) used the callback to argue for 22:51–52. That argument is a hypothesis to test. The driver said [he could not identify the person entering](https://walraven.org/simpson/mar28.html) (4467–4477).

### What has to be linked

* [November 20](https://walraven.org/simpson/nov20-96.html) 1396–1430 and 1506–1508. Park estimated seeing a light-haired person near the path junction 30 seconds before the call ended. Subtracting that from 22:55:12 gives 22:54:42. The examiner instead suggested about 22:54:30 and Park agreed. I use the 12 seconds between those readings as a sensitivity range. The later question about the person entering the house got a different answer. Do not swap these events.
* [November 19](https://walraven.org/simpson/nov19-96.html) 2118–2142 and 2230–2256. Kaelin gave 2–3 minutes from noise to hang-up, then 30–40 seconds to the path junction, where he saw a limousine. He denied stopping or waving there. Park described a stop [in March](https://walraven.org/simpson/mar28.html) (4177) and a wave [before the grand jury](https://walraven.org/simpson/gj_pt2.html) (3401–3416). Kaelin also saw the car on his return (November 19, 2336 and 2414–2438). Matching the first views to the exact same instant is an assumption.
* [Ferrara on March 28](https://walraven.org/simpson/mar28.html), 1135–1168, 1196–1218, 1451–1461 and 2235–2271. Her 22:30 came from asking Kaelin, not a second independent clock. She estimated about ten minutes of continued conversation after discussing the noise, hang-up around 22:50, and a return call about 15 minutes later around 23:05. I allow ±120 seconds on each estimate for a stress test inspired by her description of the times as approximate. This is not an empirically established error bound.

| Assumptions, before adding Ferrara | Implied first hang-up | Implied noise time |
|---|---|---|
| Match first views, Park's 30 s, Kaelin 2–3 min | 22:54:02–22:54:12 | 22:51:02–22:52:12 |
| Match first views, include examiner's cue | 22:53:50–22:54:12 | 22:50:50–22:52:12 |
| As above with [earlier 1–5 min](https://walraven.org/simpson/gj_pt1.html) (1503–1507) | 22:53:50–22:54:12 | 22:48:50–22:53:12 |
| Match first views, only require sighting during call, 2–3 min | 22:51:37–22:54:42 | 22:48:37–22:52:42 |
| No link between the views, no other time labels | Unbounded | Unbounded |

**Duration conflict.** The conversation after discussing the noise must be no longer than the time from noise to hang-up. Even reducing Ferrara's ten minutes to eight leaves a five-minute gap against Kaelin's three-minute maximum. With his earlier five-minute maximum the gap is still three minutes. Shifting any clock fails to address it.

**Alignment conflict.** Even with the examiner's earlier cue, the matched hang-up is at least 110 seconds after Ferrara's latest tested 22:52. This is separate from the duration conflict. Letting the driver see someone later than the first sighting of the car by at least 110 seconds can remove this conflict, as can using only the call interval. Neither repair fixes the duration conflict. Conversely, using only Ferrara's callback and waiting time admits hang-up at 22:53:50–22:54:00 in the matched model. Her approximate labels should not be treated as independent votes.

### Verification

`timing.py` turns each elapsed-time interval into a pair of directed bounds and computes all shortest paths. A negative cycle detects an impossible set. `driveway.py` enumerates 24 scenarios, all inclusion-minimal conflicts among ten specified rules, and removal of each source group. In its output, N means noise, B means discussion, H means hang-up, D means first view of the car, P means Park's first sighting, C means callback end, and R means the subsequent return call. An unbounded output applies to the chosen rules only. Tests independently enumerate 200 small synthetic networks and sum the observed intervals directly.

The matched estimates reproduce the general timing of the closing under selected assumptions. No unique time survives the full comparison. To discriminate the models, seek an independently timed endpoint of the local call or an independent record of the two views. The model does not transform a recollection into a measured event.

## Three restaurant clocks and a conflicting date

Run `python3 receipts.py`. [February 7 transcript](https://walraven.org/simpson/feb07.html) 446–488, 784–825, 2017–2023, 2169–2251, 2265–2347 and 3340–3494. The order terminal, card machine and employee time clock were separate. The two sides of the order record were read as 07:04 and 08:18. The transcript gives June 13 for opening but **both June 12 and June 13** in separate readings of the closing date. Only the same-date reading gives the testified 74 minutes with one fixed clock offset. Using June 12 for the close instead gives −1,366 minutes. An image of both sides of People's 33 would resolve the reading. The card slip was read as June 12 at 19:12.

I enumerated all corrections by multiples of an hour, one per device, requiring events on June 12 with order ≤ card ≤ close. Arrival can be anywhere in 18:30–19:00 before ordering and departure anywhere in 20:30–21:00 after the card. Closing the check may postdate departure. The analysis first includes the uncorrected card as a control even though witnesses called it inaccurate.

| Possible order | Card | Check closed | Consequence |
|---|---|---|---|
| 19:04 | 19:12 | 20:18 | Only eight minutes before charging and 66 minutes until the check closes |
| 19:04 | 20:12 | 20:18 | 68 minutes before charging and six to close |
| 20:04 | 20:12 | 21:18 | Order at least 64 minutes after arrival and close after estimated departure |

If the order was entered within an hour of arrival and the check closed within an hour of the charge, **only 19:04 / 20:12 / 20:18** survives. That would require subtracting 12 hours from the register and adding one to the card. This is a testable candidate, not a recovered timestamp. It does not establish the cause of either clock error. At ±3 minutes of additional error per device a card time as early as 19:15 is again possible. The output includes 48 combinations of order delay, minimum service time and closing delay, plus anchor removals. No probability is assigned to the choices.

An independent card authorization timestamp could test the candidate. The check close does not tell us when the diners left. None of these clock corrections transfers to the employee time cards.

## Does the call pattern identify an evening drive?

Run `python3 episodes.py`. The issue was already argued in the [civil questioning](https://walraven.org/simpson/nov25-96.html) at lines 627–687. The new test omits each combination of assumptions in turn and compares *all* the candidate pairs to two separate events later in the narrative.

The [interview text](https://walraven.org/simpson/oj-stmnt.html) at lines 438–461 and [deposition readback](https://walraven.org/simpson/oj_depo8.html) at 2876–2891 disagree on the content of the messages. Both put calls before a check for messages, followed by a return to Kaelin. The parking estimate was around eight and a burger run is discussed. The screen uses these four assumptions.

* **after** — the calls are after the recital. Allow any time from 18:30.
* **mobile** — both are from the cellular line. This is an interpretation of the reported drive, not a subscriber location fix.
* **forwarded** — the subsequent check coincides with one of the two forwarded events, at 18:56 and 20:55. [Carrier evidence](https://walraven.org/simpson/jun21.html) at 2518–2555 establishes incoming calls forwarded without an answer. The [civil questioning](https://walraven.org/simpson/nov25-96.html) at 136–213 describes home-line entries at both times. Those matches cannot prove who called, logged in or heard anything.
* **meal** — he returned to Kaelin before their food trip. [Kaelin](https://walraven.org/simpson/nov19-96.html) at 1926–1946 identifies his 21:37 phone entry as a callback after that trip. This is a deliberately generous upper bound, allowing zero time to make the trip.

The modeled attempts come from [Nov 22](https://walraven.org/simpson/nov22-96.html) at 5233–5275, 5991–6021, Nov 25 at 74–96, 201–213, 972–1020 and the carrier. The two home-line calls at 20:58 and 20:59 are given inconsistent destinations in questioning. They are left unspecified.

| Pair | Fewest assumptions that must be dropped to pass the screen |
|---|---|
| 14:12–13 and 14:23–24 mobile, each local then Florida | after |
| 20:58–59 house | mobile and forwarded |
| 22:03 mobile, local then Florida | forwarded and meal |

The middle afternoon attempts are included too. The output collapses duplicate pair labels in the table of relaxations. No pair on the same line passes all four requirements even without any proximity restriction. For the 22:03 pair, the first possible start is at least **67 minutes 1 second** after the last possible start of the later forwarded event, on the same carrier minute convention. A uniform clock correction cannot reverse the order. It is also at least **25 minutes 1 second** after the latest callback start if the two systems agree. Both differences use whole seconds and the most favorable endpoints.

Simpson raised confusion between days and the earlier golf trip in the deposition at 2202–2215 and 2784–2807. He also described an outgoing greeting on her own machine (Nov 25 at 326–361). Those are alternatives to examine. Passing this relaxed screen does not show that the afternoon is what he remembered. Neither the bill nor the repetition locates the 22:03 phone. A missing call, a different answering system or a recollection combining separate events is outside this four-condition model.

## Checking the disputed message against a public recording

A [public index](https://oj--simpson.blogspot.com/) links a [32-minute interview copy](https://drive.google.com/file/d/0B-bEyazi8WAuaVhSNkgzZmwwakU/view). Listen near **11:20–11:26** before looking at the two texts in `episodes.py`. This is a compressed derivative with no verified chain of custody. The digest in `audio-sources.json` fixes the copy, not its authenticity. The software only reports pattern counts and flags per window. No recordings or transcripts are redistributed.

This optional experiment needs about 5.1 GB of downloads plus a local Python environment, FFmpeg from imageio-ffmpeg, curl and time for CPU inference. I used CPython 3.13 on Apple silicon. The other scripts do not require any speech models.

```sh
python3 -m venv .cache/audio-env
.cache/audio-env/bin/python -m pip install --only-binary=:all: -r audio-requirements.txt
.cache/audio-env/bin/python listen.py
```

Use `LISTEN_CACHE` to point to an existing asset directory, `--offline` to require cached assets, `--trace` to inspect decoded hypotheses locally and `--models ctc` for the smaller exploratory baseline only. The source downloads are verified before use. Model output can vary across CPU backends. See [Wav2Vec2](https://huggingface.co/Xenova/wav2vec2-base-960h), [Whisper medium.en](https://huggingface.co/Systran/faster-whisper-medium.en) and [large-v3](https://huggingface.co/Systran/faster-whisper-large-v3).

The CTC pilot uses greedy decoding. The two Whisper models each see the same twelve windows with different start and end points, without transcript prompts. In two more runs per window, only one short segment is silenced, at 680.36–681.68 s or 682.68–683.92 s. The masks are approximate. A mute can affect adjacent syllables and alter decoding elsewhere. Other phrases are controls, including the call and checking for messages. The broader optional “me” match was added after seeing a first large-model output. These are dependent sensitivity checks, never independent votes or probabilities. Read the literal patterns in `mark()` before interpreting a missing match.

On Apple silicon the two Whisper models each recovered the adjacent “called her” and “couple of times” patterns in 12/12 unaltered windows. The check phrase matched 11/12 and 12/12 respectively. Neither model returned the complete later “she had left me” or “no new” message patterns in any of these windows. With “me” optional, large-v3 matched the first interpretation in just 2/12. Both hits vanished even when the *earlier* phrase alone was muted. I could not establish the contested wording with these tools.

## A specific New York shoe purchase to investigate

**A November 4, 1991 men's shoe charge on Simpson's account falls 17 days after a size 12 brown Lorenzo invoice for the same retailer. The item sold remains unidentified.** The lead is the particular combination of date, order, store and charge. Investigators had the underlying documents. I have no basis to claim they missed them.

Run `python3 store.py` for the join, time-window sensitivity and price checks. These page numbers refer to the PDF viewer, counting from one. Read these links in order.

1. [FBI Part 1, p.434](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-01/at_download/file#page=434) lists four size 12 orders for the New York Bloomingdale's. Match the order IDs, not just date or store. The lead list refers to department 406 while the wholesaler sheets say 540. The same four order numbers, dates and quantities link the two lists. The [supplier's own directory](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=459) prints 540 and 406 together in the same listing.
2. Read the [brand catalog](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=460) and the “invoiced” column on [p.466](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=466), [p.468](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=468) and [p.469](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=469). Some orders have a separate size 13 line. “1 of 4” on the October size 12 line counts one size 12, not four.
3. [Part 2, p.587](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=587) describes the card file. [Page 589](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=589) is a summary, [p.591](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=591) the underlying entry at top right. These are the **same charge**. The separate September 1992 entry on p.590 names a different label. The November entry only identifies men's shoes.

| Order | Ordered in 1991 | Invoiced in 1991 | Size 12 style | Days from invoice to November 4 |
|---|---|---|---|---:|
| 93675 | Mar 18 | Mar 19 | 36810 black | 230 |
| 96847 | Jun 3 | Jun 4 | 36810 black | 153 |
| 95102 | Apr 19 | Aug 30 | 36887 olive | 66 |
| 13239 | Oct 17 | Oct 18 | 36820 brown | 17 |

The delay from order to invoice ranges from one day to 133 days. Treating an order date as delivery would especially distort the olive pair's timing. If one looks back 14 days from the purchase, no invoice qualifies. At 17–65 days only brown qualifies. By 230 days all four do. **No stock lifetime is known.** [Part 8, pp.83–86](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-08/at_download/file#page=83) documents an earlier black Lorenzo return without a usable size. It cannot be deducted from this set with certainty.

Assuming 8.25% tax on the full purchase and nearest-cent rounding, the only pretax amount is $383. The [trial price](https://walraven.org/simpson/nov20-96.html) at line 4986 was $160. One such pair would leave $223 unexplained and two would leave $63. The charge does not identify any second item or establish a purchase at that price. **Correction to the initial search.** [Bodziak on January 16](https://walraven.org/simpson/jan16-97.html) 3754–3755 explicitly classified the photographed shoes as black. Requiring that color changes the shortest gap to 153 days. See the photo analysis below. The invoice does not establish delivery, a sale to Simpson or even who made the charge. No odds of a match can be assigned without stock, sales and shopping histories.

[The salesperson](https://walraven.org/simpson/jun20.html) at 304–346 and 373–384 remembered size 12 and a boot for Buffalo. At 498–504 he doubted he would have recommended that style for those conditions. [Simpson](https://walraven.org/simpson/oj_depo5.html) at 415–422, 607–608 recalled dress shoes, possibly winter boots, and taking shoes from this store to Los Angeles. [Bodziak](https://walraven.org/simpson/nov20-96.html) at 5692–5702 and 5812–5816 attributed the September 1993 photograph to the Lorenzo design. [Simpson disputed identification](https://walraven.org/simpson/jan13-97.html) at 3694–3725. The next discriminator would be an itemized sales slip or a return keyed to the November entry. Even proving a purchase could not identify the wearer at the scene.

## The glove purchase, checked to the cent

Run `python3 purchase.py`. A [card image, item 022](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=585) has three glove descriptions. An [FBI summary](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=95) describes three pairs and $109.87 on December 18, 1990. The [buyer's reading](https://walraven.org/simpson/jun15.html) of exhibit 372-A (3081–3114) identifies one line for two pairs at $77 total, after 30% off. The [civil testimony](https://walraven.org/simpson/nov06-96.html) at 2651–2677 agrees on that price.

* The [city's historical clothing tax table](https://www.nyc.gov/html/records/pdf/govpub/2397mm5_06.pdf#page=79) gives 4% state, 4% city and 0.25% transit district. Under ordinary total rounding, $109.87 implies exactly $101.50 taxable. The unexplained amount is $24.50 before tax. If the same markdown applied, $35 is the unique list price on a cent grid. A 50% reduction on $49 also fits. Rounding the tax per pair instead changes the residual to $24.49.
* Three identical $38.50 pairs would cost $125.03 including tax, $15.16 too much. Two at $38.50 and one at $24.50 reconcile both accounts. This is arithmetic compatibility only. No style or recipient is inferred for the third pair.
* [An early memo](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=182) uses a different lining description from the buyer's testimony. The buyer also disputes the final digit of the style code and says the receipt supplies neither size nor color and cannot identify the courtroom gloves (3148–3167). Pricing does not resolve any of that.

A possible photo source is [the Buffalo sideline assignment](https://www.latimes.com/archives/la-xpm-1990-12-21-sp-6789-story.html) for [December 23](https://www.pro-football-reference.com/boxscores/199012230buf.htm), five days after the purchase. That predates the [Chicago photograph](https://walraven.org/simpson/sep11.html) at lines 2043–2056 and 2116–2145 by six days. An assignment is not proof of what he wore.

## Reviewing the scans

The [FBI release](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson) is mirrored at the [Internet Archive](https://archive.org/details/oj-simpson-fbi-files). I used the mirror's original PDFs, verified against its file manifest, with SHA-256 values recorded here. Scans can contain personal details. Keep them local. No account numbers or images are needed for the analysis. The program checks the hand-entered data and any downloaded source bytes. It cannot certify a transcription.

```sh
python3 vault.py --download 01 02 03 08
python3 store.py
python3 purchase.py
```

The four scans take about 214 MB. The scripts also work with just the published page references. For optional local OCR on macOS use `swiftc scan.swift -o .cache/scan && .cache/scan .cache/vault/02.pdf .cache/vision/02 589 591`. For a second reader install `ocr-requirements.txt` in a separate Python environment and run `python3 rescan.py --part 02 --pages 589:591`. Specify all nine parts to `vault.py --download` before a complete scan. OCR frequently drops digits, shifts columns or misses these pages entirely. Always check the rendered page. `VAULT_CACHE` can point to an existing folder containing the numbered PDFs.

## Reconstructing the national size 12 count

Run `python3 reconcile.py`. Compare these hand transcriptions directly with the scans.

* [Part 1, pp.429–437](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-01/at_download/file#page=429) gives a headline of 296, then store leads. In `leads.tsv` each entry is order date, order number(s), and size 12 quantity. A plus sign groups two numbers under one quantity. C indicates an explicit closeout label. The list yields 37 locations, 71 dated entries, 73 order numbers and **292** units.
* [Part 2, pp.456–459](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=456) gives 40 directory listings. Costa Mesa, Bellevue and Dallas are absent from those 37. Bellevue has a size 13 entry on p.466. I found no clear size 12 Dallas entry. The directory is a list of contacts, including a Yonkers listing without exact stores.
* [Part 2, pp.461–469](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=461) gives the supplier printout. Each line in `supplier.txt` starts with the page. Each order has one or more `style:quantity` values separated by +. A multiplier repeats a row. Count only size 12, use the first number in “x of y”, and keep repeated rows. This yields **296** across 188 rows and 74 orders. Two bottom lines are partly clipped (86769 on p.463 and 21821 on p.466). Dropping both yields 294. Their inclusion is consistent with the separate store list. The transcription is inspectable, not independent verification of the scans.

### Exactly where they differ

Of 71 entries, 69 agree by number and summed quantity. The [Syms list on p.435](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-01/at_download/file#page=435) has 31173 with 31181. [The supplier on p.467](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=467) appears to have 31178 with 31181. The store, date, companion number and combined 23 agree. If those are the same, two quantity differences explain the net gap.

| Change from the store leads | Units |
|---|---:|
| Store leads | 292 |
| Add Costa Mesa 89870 on p.465, absent from the leads | +6 |
| Use 13 for Syms 31322 on p.467 in place of 15 on p.435 | −2 |
| Supplier printout | 296 |

**There is a break between years.** All 21 orders from 1990 containing several size 12 rows repeat a style code within the order. None of the 18 such orders from 1991–93 does. A particularly clear example on p.464 is ten identical size 12 lines for 86986, each reading “1 of 1”. We cannot tell if these point to separate pairs, a printing issue, or detail lost in the report. The four New York Bloomingdale's rows all fall in 1991 and have no such within-order repetition.

The [criminal testimony](https://walraven.org/simpson/jun19.html) at lines 2870–2888 and 4321–4337 distinguishes distribution and returns. The [civil testimony](https://walraven.org/simpson/nov20-96.html) at 5673–5679 speaks of 299 sold from 1991 through 1993. I cannot derive 299 distinct sales from these records. By order year, 116 of the 296 units are from 1990. Of the remaining 180, 137 are at locations marked for closeouts. Part 1 p.429 explains that these could be unsold stock from other stores. There is no justification here for either deducting all 137 or counting each as a new pair. Distribution, resale and distinct wearers are different quantities.

## Independent tests against retail records

Run `python3 retail.py`. These are cross-checks using stores where the FBI obtained additional records. Matching by style, store and dates has limits. No individual pair has a serial number here.

**California.** [The supplier sheet, p.465](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=465) repeats 36587 (olive Lyon) six times at each location. [The FBI review of store records, Part 3 pp.41–43](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=41) gives approximately November 16, 1990, as the receipt date, the invoice day on both supplier entries. It also mentions a redacted November 30 order. The link is conditional.

| Store | Size 12 on printout | Size 12 received | Olive size 12 received | Days until first and last listed sales |
|---|---:|---:|---:|---:|
| Costa Mesa | 6 | 4 | 1 | 31–107 |
| San Francisco | 12 | 9 | 1 | 36–143 |

The retail dispositions balance exactly by store and color, counting both pairs in a January 12 sale and only the March 19 size 12 side of an exchange. Three pairs sold in December **1990**. Whatever population was counted in civil testimony, real sales precede the stated 1991–93 interval. There is no basis for applying a correction factor from these two stores across the country.

**Denver.** [Two size 12 Lorenzo receipts](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=48) at the same store line up by color with [the two supplier entries](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=467). The customers' initial phone order dates were unknown.

| Color | Retail sale, 1992 | Supplier order | Invoice | Price |
|---|---|---|---|---:|
| Blue | July 16 | July 17 | July 20 | $195 |
| Brown | Sept 15 | Sept 16 | Sept 17 | $185 |

Both retail dates are **one day earlier** than the corresponding supplier order, and two to four days before invoicing. [Baton Rouge, pp.58–59](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=58) separately describes an order placed March 11, 1991, recorded the next day by the supplier. That comparison involves a retailer invoice, not a consumer sale. For Huntington the four printed size 12 rows are model 36520 (Lyon), while the lone [indexed sale, p.99](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=99) was described as Lorenzo. The two sources could cover different inventory.

**What survives for New York?** A short interval alone cannot tell us whether the brown pair had already been promised to someone or whether earlier pairs were still available. The actual Denver prices vary from the $160 courtroom estimate. Their sum would leave $3 unexplained before tax, even if one transferred both prices across stores and years. None of the three possible two-pair combinations matches $383. The dates and prices highlight uncertainty. They do not identify a shopping basket.

[An October 1994 check at Bloomingdale's](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=99) found no record by size or style, though the buyer remembered Lorenzo. [Part 3 p.183](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=183) says Los Angeles police would keep the interview notes. [Cochran's reference to $38 slippers](https://walraven.org/simpson/jun20.html) at 67–76 and 125–130 supplies no transaction date, so I cannot link it to the November charge. The specific remaining targets are the original itemized merchant copy, the interview notes and any dated return record.

## Did the kitchen visit come before or after the Bronco?

Run `python3 reversal.py`. This tests Simpson's own sequence before the airport trip. No clock, driving-time estimate, shoe identification or witness credibility score enters the test.

1. In the [June 13 police interview](https://drive.google.com/file/d/0B-bEyazi8WAuaVhSNkgzZmwwakU/view) listen at **13:08–13:34**. Answering a question about the Bronco, he recalls bleeding at home and **then** going to the Bronco. The [public text](https://walraven.org/simpson/oj-stmnt.html) at lines 509–515 has that order. The recording also has a brief comment after the detective's acknowledgment that this text misses. The [civil exchange](https://walraven.org/simpson/nov25-96.html) at 1961–2004 recognizes that comment. Allow Simpson's explanation that the retrieval was for phone accessories. It does not change which event came first.
2. On January 23, he placed the trip to the kitchen [after returning from the Bronco](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-2/#u-1055457). He described [wiping his hand](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-2/#u-1055598) there and then going to the limousine. The car he went to after wiping his hand is explicitly clarified as the limo ([lines 9130–9154](https://walraven.org/simpson/oj_depo2.html)).
3. On January 24, he explicitly confirmed [the visit with Kaelin came after the Bronco](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-3/#u-1057402). He identified [the counter and his finger as the first time that day he noticed what he thought was blood](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-3/#u-1058279).
4. **The key connection is February 26.** After the lawyer read back the passage including “and then”, Simpson [agreed the recollection referred to the mark on his little finger and the drop on the counter](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-8/#u-1077960). He [clarified the item as a case](https://walraven.org/simpson/oj_depo8.html) at 1380–1404. He also explained at 1570–1593 that linking what he saw with other blood was an assumption.

The script keeps four events separate until it connects the two accounts. With the same departure trip, the same remembered observation, and both chronological statements taken literally, **no order works**. Removing any one of those four conditions makes an order possible. This can be checked by enumerating all 256 assignments of four ranks to four labels. The ranks carry no duration.

A plausible alternative matters. Someone can be bleeding before a trip and first **notice** it afterward. He could have been describing presumed bleeding, used “then” loosely, or reversed events from memory. The later identification makes the distinction worth asking about. The discrepancy cannot date an injury, place him at the crime scene, or show intent.

### Checks that do not enter the calculation

* [Kaelin's 1994 grand jury answer](https://walraven.org/simpson/gj_pt1.html) at 1999–2016 placed him at the doorway in response to a question about hair. [His 1995 testimony](https://walraven.org/simpson/mar22.html) at 3394–3416 allows perhaps a foot into the kitchen. In [his deposition](https://walraven.org/simpson/kk_depo1.html) at 5291–5337 he expressly denied looking through a cupboard, estimated about fifteen seconds and said Simpson stayed in view. Simpson had described Kaelin searching a cupboard. [Kaelin in the civil trial](https://walraven.org/simpson/nov19-96.html) at 2874–2888 did not see the dabbing. At 5993–6007 he conceded some ambiguity about entering the kitchen area. He could miss a small gesture. These are repeated recollections by one witness.
* [Baden's account](https://walraven.org/simpson/dec17-96.html) at 584 and 624–644 also has the car before the house, but he qualified what he knew about the injury. His source was Simpson. [Closing argument](https://walraven.org/simpson/jan21-97.html) at 2154–2161 and 2584–2599 discusses the finger and the phone. The contribution here is the explicit event matching and the test of which assumptions create the conflict. I cannot establish that nobody noticed it earlier.

The output includes video links with five seconds of lead-in. These are navigation aids from The Simpson Matter's synchronization metadata. YouTube titles were checked with oEmbed. Timing labels are approximate, and I used the written deposition exchanges to code the rules. The two transcript sites need not be independent.

## The intervening Chicago call

Run `python3 bridge.py`. This tests a proposed foundation for a travel agent's account about a sound during a call. It cannot identify a caller, locate a sound or establish what broke.

* [The July 13 discussion](https://walraven.org/simpson/jul13.html) at 162–188 and 374–390 involved a proposed conference call through Hertz. The first description says June 12. [On August 23](https://walraven.org/simpson/aug23.html) at 3793–3800 counsel gives June 13. At 3824–3856, after further inquiries, the defense proposed that American Airlines connected the call. The hotel bill reportedly puts the airline call at **08:27** and activity in the airline ticket record at **08:24**. At 3932–3944 the court considered unsynchronized clocks plausible and distinguished caller identity from the contents of the call. This was discussion of what a witness might say.
* [Merrill on July 13](https://walraven.org/simpson/jul13.html), lines 3632–3653 and 3697–3719, identified three calls from the room on exhibit 490. [His records as read in the civil case](https://walraven.org/simpson/dec05-96.html) at 1360–1392 place them at **08:25, 08:32, 08:34** Chicago time. His first conversation was about fifteen seconds. The three durations in the model are approximations. The 08:48 callback came after checkout (1442–1456).
* [Simpson on November 25](https://walraven.org/simpson/nov25-96.html) at 4604–4628 describes being on and off the phone and does not clearly recall the conference. [His deposition](https://walraven.org/simpson/oj_depo5.html) at 2503–2514 similarly allows several holds. Earlier, [both sides stipulated](https://walraven.org/simpson/feb16.html) at 517–528 to a five-minute police call at 06:05 Los Angeles time (08:05 Chicago). The later [08:30 suggestion](https://walraven.org/simpson/jan13-97.html) at 786–790 was embedded in a lawyer's question. It is too late even for the first Merrill call. Do not attribute that time to Simpson as a freestanding assertion.

### What each billing convention requires

Assume the airline entry was written **during** the hotel call, whole seconds in the indicated minutes, a single line without call waiting or overlap, and the Merrill clock as reference. Allow zero time for setup or transfer. Intervals can touch. Enumerate all possible slots among the three Merrill calls. Results are the smallest absolute clock corrections in seconds that can make the proposed link feasible.

| Interpretation | Only hotel adjustable | Only airline adjustable | Both adjustable, maximum per clock |
|---|---:|---:|---:|
| Hotel records start | 121 | 121 | 61 |
| Hotel records end | 61 | 16 | 16 |

If 08:27 marks a start, even 08:24:59 precedes 08:27:00 by 121 seconds. Giving both systems a 60-second error allowance still fails by one second under these assumptions. If it marks an end, aligned clocks would require an uninterrupted call spanning the separate 08:25 contact. Removing just that contact makes the end interpretation feasible without any clock change. The 16-second result uses the approximate 15-second conversation, with the activity moved from 08:24:59 to 08:25:15. Even a one-second contact needs a two-second adjustment.

The original paired hotel and airline records, field meanings and clock calibration are missing from this analysis. A separate booking action, another line, hold and transfer, or modest clock differences could explain the entries. This isolates a check on the particular one-call interpretation. It does not rule out a Chicago injury.

## Does the recorded sequence survive a change of excerpt?

Use `audio-requirements.txt` and run `python3 order_audio.py`. The existing audio manifest pins the public recording and two models. With those files already in `LISTEN_CACHE`, add `--offline`. The optional `--trace` keeps local decodes for review. Only flags are printed by default.

In the interview copy at 13:08–13:34, listen for the question about the vehicle, the house recollection, the connective, and the retrieval. The human reading and the deposition readback are primary. I decoded fifteen windows per model, starting at 786–791 seconds and ending at 810, 813 or 815 seconds. Each window was processed separately with no prompt. They overlap heavily and are **not independent votes**.

| Pattern | medium.en | large-v3 |
|---|---:|---:|
| Strict bleeding, house, then, Bronco | 9/15 | 9/15 |
| “believing at my house” instead | 6/15 | 6/15 |
| House, then, Bronco or Broncos | 15/15 | 15/15 |
| Phone out of the Bronco (singular) | 15/15 | 14/15 |
| “whatever that is” | 13/15 | 15/15 |
| Explicit case, battery, accessory or similar term in the word list | 0/15 | 0/15 |

The homophone check and the relaxed order pattern were added after reading the results. The strict counts are retained. The recording supports the existence of an extra comment. Nothing in this test determines what that comment referred to. An automatic transcript of the whole interview from medium.en with word timings instead fell into repetition near this passage, illustrating why an isolated machine reading should never decide it.

### A call within a call

Run `python3 overlap.py`. Use `python3 archive.py cr_depo2 3831 3889` and the other ranges in the script to inspect the wording. The times are Los Angeles local on June 12. The program checks 20 passages, then computes the union of possible seconds when Reichardt heard Simpson turn away and ask about scores. Compare that with the intersection of all candidate intervals for Kaelin’s own long-distance call. Assume synchronized clocks, displayed start minutes truncated and an eight-minute billed call lasting 421–480 whole seconds. The billing convention is a hypothesis. The March examination switches from eight to about seven.

* At exactly 9 for eight minutes, the interruption would be at 9:04 to just before 9:08, entirely during Kaelin’s call under those assumptions. Using the witness’s ±2 minutes and 7–8 minute duration, and leaving just one second for the 8:59 call, the interruption can start as early as 9:02:31. Up to 88 possible seconds then precede the latest start of Kaelin’s call. These are bounds, with no probability weighting.
* If the last call really went to the family as Simpson agreed at trial, it could begin no earlier than 9:06:01 in this model. At the nominal times that becomes 9:08, leaving three minutes until Kaelin’s nominal 9:11 hang-up for the call and everything in between. The deposition allowed a different order. “About nine” can accommodate several minutes. A gap, another phone user or an inaccurate clock changes the inference.
* Reichardt heard no reply and could identify neither a room nor a game. He inferred Kaelin. Kaelin expressly described talking to Simpson while on another call, including about change. The overlap does not exclude him or establish a visitor. The useful follow-up would be an independent call record or the other caller’s account of interruptions. Never use these bounds to identify a speaker.

The proposed television check also has limits. Reichardt remembered being in the middle of a possible war movie on cable, ending around ten (`cr_depo1` 2795–2827 and `cr_depo2` 4369–4419). A [June 8 newspaper, printed page 19](https://archives.kdl.org/The%20Lowell%20Ledger/1994/06_June/06-08-1994.pdf#page=10) shows *The Bodyguard* from 8 to 10 on HBO, *Split Second* until 9:30 on Cinemax, and the NBA game starting at 7 Eastern. This is Michigan. A Century Cable Los Angeles listing and a firmer title or scene would be needed for a local check. A simultaneous live game would have been scheduled to start at 4 Pacific. There is no reason to assume a question about scores meant a live broadcast.

### The Bentley bag before and after the kitchen

`python3 satchel.py` checks 25 passages. The jury heard the dispute about the **identity** of Exhibit 899 (see the argument in jan21-97, 2767–2777). Simpson tentatively accepted it, while Kaelin and Park rejected it. The tagged bag could have been little used. Park viewed the original at a distance, had been shown photos, and acknowledged confusing a different bag with a duffel. Read nov20-96 through line 3172 for his correction about who told whom. The June interview read back at 4210–4240 concerns the offer to retrieve a bag. It does not identify Exhibit 899. Repetitions in testimony and closing arguments are not additional eyewitnesses.

The second issue is **position**. Remove every identification, color and disputed word. In [Simpson’s account](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-2/#u-1055516), he moved two bags from the Bentley. He put the white one just inside the door and [left the other outside it with his grip](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-2/#u-1055559) **before** going into the kitchen. [Video index around 4m46s](https://www.youtube.com/watch?v=h8eBVuJw_6g&t=286s) and [around 7m55s](https://www.youtube.com/watch?v=h8eBVuJw_6g&t=475s). [Kaelin](https://walraven.org/simpson/kk_depo1.html) 5376–5418 separated the taillights from the entry by about 25 feet. On [day two](https://walraven.org/simpson/kk_depo2.html) 2633–2655 he said he went toward the same knapsack **after** coming back out. Crucially, [at trial](https://walraven.org/simpson/nov19-96.html) 2860–2866, 2890–2908 and 6011–6013 he said he saw it still there. He did not see the actual pick-up. Park saw the pick-up but did not know where Simpson had just come from (mar28, 5217–5244).

Under the same kitchen visit, two starting items and no replacement or return, none should still be there. The script enumerates relaxations. Another object, a move back, a sequence or location error, or Kaelin reacting to a remembered location can reconcile the accounts. The trial examination also exposed an earlier omission by Kaelin (nov19-96, 6069–6079). There is no basis here to infer a sixth traveling bag, what was in it, or that an exhibit was substituted.

### Correction and model totals

Use the current `supplier.txt` and run `python3 split_models.py`. I corrected my earlier reading of four order codes after enlarging [Part 2 p.465](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=465) and [p.468](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=468). On the former, align across the tilted sheet by **row index**, starting with four rows of order 88983. The correct codes are 36587 on 89008, 36810 on 89155 and 36810 on all three 89579 rows. On p.468 the middle entry of 93305 is 36526. The per-code counts from the earlier release are superseded. No quantities, New York Bloomingdale’s rows, California comparisons or year totals change.

The [October 3 memo](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=84) gives 296. The [January 13 report](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=220) gives a useful extra check on [p.223](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=223). The difference breaks down by the [catalog prefixes](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=460).

| Size 12 counts | Lorenzo (368) | Lyon (365) | Total |
|---|---:|---:|---:|
| Supplier order rows | 188 | 108 | 296 |
| If the Syms lead replaces the 31322 count | 190 | 108 | 298 |
| January report | 190 | 109 | 299 |

The two-pair Syms difference would account for the entire Lorenzo gap if both extra pairs are of the only style on the supplier entry. That still leaves one Lyon. A second fax copy [Part 6 p.333](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-06/at_download/file#page=333) has fourteen 86769 lines together. [Page 334](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-06/at_download/file#page=334) clears up the clipped single Lyon on 21821. Copies of a printout count once. On p.333 a damaged quantity for 87662 can resemble four. The clearer Part 2 p.464, Part 1 p.46 and the lead total of four across four rows favor one. Reading it as four gives 299 but the wrong split of 191 and 108. None of the 16 stress tests matches both columns. This is a way to reject a tempting single-digit explanation. A revised supplier list, returns or a different population remain possible.

### Reproducible search and false matches

`python3 sworn.py` inventories 19,078 adjacent questions and answers in the selected deposition and trial ranges. Of those, 14,683 pass the stated length and text filters. Section boundaries only approximate speakers. Additional documents in `witness-sources.json` include readbacks, other speakers and arguments. Of 219 files, 90 supplied 13,262 eligible question and answer pairs on selected topics. The corresponding subset of Simpson material has 4,505. Explicit Q/A labels are required. Missing labels, objections, quoted material and interruptions can prevent a match. This is a partial search, with no automated credibility or authorship judgment.

For a fast text check use `python3 audit_pairs.py`. To recreate the full ranking, install Python 3.13 and curl. Cache transcripts once. A cold start takes time because the requests are serial and deliberately spaced. Run inside this directory.

```sh
python3 -m venv .cache/qa
.cache/qa/bin/python -m pip install -r qa-requirements.txt
.cache/qa/bin/python retrieve.py --download --limit 0 > .cache/ranked.jsonl
.cache/qa/bin/python witness_search.py > .cache/witness.jsonl
python3 audit_pairs.py .cache/ranked.jsonl .cache/witness.jsonl
.cache/qa/bin/python context_check.py .cache/ranked.jsonl .cache/witness.jsonl
```

Use `--limit 2200` instead of `--limit 0` and `--limit 1000` for the witness script to concentrate on the high-similarity end. Do not compare the shortened total with the full total. Public model revisions and hashes are in `qa-models.json`. Local CPU inference only. First search used MiniLM on questions across different documents, maximum four neighbors per question before deduplication. Second used whole Q/A pairs and six neighbors in other files. Both ran a DeBERTa cross-encoder in both directions. A queue line gives cosine similarity, forward and reverse contradiction scores, then both locations as document and inclusive HTML line range. Numerical results can differ with hardware and versions.

| Search | Comparisons | Cosine ≥ .80 and both scores ≥ .95 | Still ≥ .95 in all three context tests | Same test after rotating partners |
|---|---:|---:|---:|---:|
| Selected Simpson sections | 31,771 | 445 | 34 | 15 |
| Across document sets | 23,343 | 157 | 14 | 7 |

Scores nominate reading material. They cannot count discrepancies. The context test reads source lines including Q/A labels with up to 0, 12 and 28 nearby words on each side, subject to the 256-token input limit. Even zero differs from the initial input, which removes labels. Re-pairing by half the list preserves the marginal inputs and breaks most topical links. It supplies a noise comparison, not a labeled baseline. The windows overlap and clips from the same testimony are correlated.

For example, the same question about locking a door, answered differently on two separate occasions, scored above .999 both ways. With 12 surrounding words the lower score fell to .134. Another hit compared blood *in* the house with blood *at* the house and dropped the witness's qualifications. For the real disagreement about Exhibit 899 the lower score fell below .95 with 28 words of context. Read the testimony regardless of the score.

### Merchant lookup coverage

`python3 lookup.py --download` checks hashes and searches a fixed selection of 288 public transcript and related documents. Once cached, omit the flag. This is a deliberately slow first download. To inspect OCR separately run `python3 lookup.py --ocr .cache/ocr2` after `rescan.py` on all parts, optionally adding the directory of Vision output. The manifest builder is `collect_text.py`. Files are counted once per pattern. These searches normalize whitespace, not line breaks inside words or arbitrary digit errors.

I found the retailer in 19 text documents and Lorenzo in 10. No exact matching shoe charge, supplier order number, catalog codes or tested date formats emerged. In the nine public PDF parts each of the two OCR passes covered 2,762 pages. Vision found order 13239 on two pages and Tesseract found five. Inspection showed copies of the same order. Both missed the exact amount even on the known statement. There were 46 empty Vision outputs and 18 empty Tesseract outputs. The negative keyword result cannot establish that no itemized record exists. Search performed locally. Do not publish the raw documents, OCR, transcripts or temporary queues.

### A missing question changes the possible meaning of the closet answer

At **18:04–18:21** of the [interview copy](https://drive.google.com/file/d/0B-bEyazi8WAuaVhSNkgzZmwwakU/view), listen for the officer asking about the recital, the negative answer and the description of a white shirt and slacks. Compare [the short public text](https://walraven.org/simpson/oj-stmnt.html), lines 647–677. It jumps from the brand to a question about the pants. Its own header (lines 14–22) credits a retyped magazine version. This is an omission in that text. No inference about the original police transcript or the reason for the omission is warranted.

**Why it matters.** It is tempting to take the closet answer as a statement about the golf trousers and contrast that with the later recollection that they were in the bathroom. In [day two](https://walraven.org/simpson/oj_depo2.html), 10608–10658, Simpson says he hung up the recital clothes and then put his golf pants back on. [Day four](https://walraven.org/simpson/oj_depo4.html) 1727–1739 and 1787–1793 separates black recital pants from blue golf pants. [Day eight](https://walraven.org/simpson/oj_depo8.html) 6387–6427 denies hanging up the latter. [Kardashian](https://walraven.org/simpson/rk_depo1.html) 4615–4623 and 4675–4701 remembered dark pants in the bathroom, from some distance. This cannot identify a pair. The officer returns to golf shortly afterward. Both readings of “pants” remain possible, so this does not establish another inconsistent statement by Simpson.

Use `python3 recital.py` for the source markers. With the audio setup above, run the following in the same cache. Allow several GB if not already downloaded.

```sh
.cache/venv/bin/python landmarks.py --decode
python3 align.py
.cache/venv/bin/python recital.py --audio
```

The first command locally decodes the entire audio copy with two word-timed models and stores private queues. Use `--offline` if inputs are already cached. The second matches exact runs of 3, 4 or 5 normalized words and compares the intervening spans for six or more excess recognition tokens and at least two seconds. It retains overlaps between models that also intersect on the printed page. These are candidate regions only. The settings produced 5, 6 and 8 overlaps respectively. The recital region appeared at all three settings. The whole-file medium model failed badly around 13:12 including repeated words and a gap. Short window results cannot be generalized to every decode.

The third command retests the recital passage with six overlapping windows per model, then mutes the question, the response and both in turn. Starts, masks and the vocabulary were chosen after listening and inspecting whole-file output. All 12 intact windows contain *recital*, 11 match the question pattern and all contain a white shirt. With the entire exchange muted the recital and white shirt matches vanish. The models disagree on slacks versus flats. Even with the answer muted, the question alone succeeded inconsistently. These controls help locate a passage in one compressed recording. They cannot authenticate it, resolve all words or identify which trousers were meant.

### Separate the two flights back to Los Angeles

Run `python3 return_flight.py`. It checks all eleven American flights from O’Hare to Los Angeles in the [June 13 carrier data](https://doi.org/10.7910/DVN/HG7NV7/BH5P0X). The earlier script's return leg is the one identified **on the golf bag**.

| Source | Flight | Chicago departure | Los Angeles arrival |
|---|---:|---:|---:|
| [Partridge, July 13](https://walraven.org/simpson/jul13.html), 5163–5165 and 6222–6225 | 1691 | 09:15 | 11:08 |
| [Golf bag tag, March 29](https://walraven.org/simpson/mar29.html), 4198–4204 and 4240–4242 | 1103 | 10:26 | 12:15 |

The Chicago tag time of 09:21 was **six minutes after** the first departure and 65 minutes before the next American departure on that route. [Merrill](https://walraven.org/simpson/jan08-97.html) 2216–2262 estimated that he missed the first by five minutes and sent the bag on a later plane. These records fit. They do not prove when he arrived, that the bag flew or when anyone retrieved it. At [Thompson's estimate](https://walraven.org/simpson/jul18.html) 3444–3449 of noon for Simpson's return home, only 52 minutes separate the earlier gate arrival and the house. The other plane was still 15 minutes away. The script varies the estimated home time by half an hour.

The question is whether **one change from jeans to dark trousers** would fit the return accounts. [Simpson](https://walraven.org/simpson/oj_depo7.html) 7259–7283 placed it at the hotel. [Kilduff and Partridge](https://walraven.org/simpson/dec05-96.html) described jeans outside the hotel (2118–2124) and aboard the return flight (2348–2366). Partridge was unsure at the exit (2420–2426). The same witness described jeans at boarding in the criminal case. [Simpson at trial](https://walraven.org/simpson/nov25-96.html) 6115–6128 allowed a change on board and at 6396–6449 agreed that he had no jeans on in the home arrival video. With the exit recollection, only a change after deplaning fits all except the deposition, conditional on the one-change assumption. Without it, a change on board fits as well. There is no location evidence for a change, nor any basis to infer disposal.

Check the **opposite direction** before treating recollections of fabric as conclusive. On the flight *to* Chicago, [Valerie in July](https://walraven.org/simpson/jul13.html) 2010–2015 allowed khaki or light blue. In [December](https://walraven.org/simpson/dec11-96.html) 5030–5046 and 5064–5068 he specifically rejected jeans. [Park](https://walraven.org/simpson/ph_jul05.html) 1199–1205 before departure and the [airport greeter](https://walraven.org/simpson/dec05-96.html) 1170–1180 after arrival both recalled jeans, as did [Simpson](https://walraven.org/simpson/jan13-97.html) 649–654. These accounts differ over the very distinction at issue on the return.

A separate disagreement affects attribution of the request at the house. [Vannatter](https://walraven.org/simpson/mar17.html) 1663–1665 and 1697–1710 said he requested detention, denied ordering handcuffs, and [repeated that denial](https://walraven.org/simpson/dec09-96.html) 3785–3787. Thompson attributed the instruction to him but was unsure which expression was used (July 18, 3437–3446 and 4548–4561). This could be a difference between intent and interpretation. It has no bearing on the clothing or the identity of the killer.

## Two unrelated 9:37 calls

Run `python3 two_calls.py` to compare two estimates made in 1994 against telephone entries introduced later. The two calls came from different places. They provide a control for how far recollections of time can move, even on the same night. The calculation treats each reported start minute as 60 possible whole seconds. These windows are conditional on that convention and clock accuracy.

* **Glasses.** [De Bello at the preliminary hearing](https://walraven.org/simpson/ph_jun30.html), 5685–5708, put the pickup he saw at about 21:00–21:15. [Crawford](https://walraven.org/simpson/feb07.html), 2414–2481, described searching during a call from Juditha Brown. [The July 6 stipulation](https://walraven.org/simpson/jul06.html), 1809–1836, puts its start at 21:37 and the call to Nicole at 21:40. The latest end of the manager's estimate precedes the earliest possible pickup by **22 minutes**. He distinguished seeing the pickup from being told about the envelope (5718–5760). Direct observation can establish sequence more reliably than the minute.
* **Back from dinner.** [Kaelin at the grand jury](https://walraven.org/simpson/gj_pt1.html), 844–860, estimated parting with Simpson at about 21:40–21:45, followed by a call from his room. [Exhibit 189 as read back at trial](https://walraven.org/simpson/nov19-96.html), 1932–1946 and 6669–6697, puts the seven-minute call at 21:37. Even a start at 21:37:59 is **121 seconds** early. [Shown the record](https://walraven.org/simpson/kk_depo1.html), 3592–3611, he put the return around 21:33. This is a relatively small correction to an estimate. It gives no further observation of Simpson.

**What this changes about the last restaurant sighting.** Treat both stipulated calls as lasting exactly two minutes. Counting Crawford's approximate five minutes to Nicole's callback from the first call's start gives 21:42, from the end gives 21:44. One minute of leeway around the latter admits both the 21:43 in [closing argument](https://walraven.org/simpson/sep26.html), 981–985, and the 21:45 in [examination](https://walraven.org/simpson/feb07.html), 2617–2637. Neither is a third telephone entry in these sources. Do not count that as another discrepancy.

The manager's 15–20 minutes after the 21:33 punch refers to his **last sighting**, and he specifically disclaimed seeing Goldman leave (preliminary hearing 5823–5837). Even allowing a two-minute punch-clock error gives a possible last sighting of 21:46:00–21:55:59. Crawford's approximate 21:50 exit fits that range. She explained why she had looked at her watch in [civil testimony](https://walraven.org/simpson/oct25-96.html), 434–462. A last sighting is only a lower bound on departure. The phone entries establish neither Goldman's arrival at Bundy nor a time of death.

## What fits into the two evening voicemail calls?

Run `python3 voicemail.py`. This check concerns **how much could fit**, independently of whether anyone checked a message or where the phone was.

* [January 24 deposition](https://walraven.org/simpson/oj_depo3.html), 4719–4755 and 4834–4854. A 07:06 entry billed as eight minutes turns into a description of an eight-minute message in the questioning. Simpson treated its origin as an assumption. The [November 22 examination](https://walraven.org/simpson/nov22-96.html), 5009–5019 and 5651–5669, uses eight minutes for the morning message and five for the alleged evening retrieval. He denied hearing it.
* [Carrier evidence](https://walraven.org/simpson/jun21.html), 2386–2402 and 2529–2555, gives rounding up, confirms five billed minutes at 18:56 and identifies two unanswered incoming calls forwarded to voicemail. The custodian lacked the exact duration of the first. [November 25](https://walraven.org/simpson/nov25-96.html), 144–195, describes one minute at 20:55. [January 22 argument](https://walraven.org/simpson/jan22-97.html), 295–316 and 410–415, claimed two retrievals.

Assume the same rounding rule on all three entries. Whole-second durations are 421–480 seconds in the morning, 241–300 and 1–60 in the evening. At normal speed the first evening session alone can fit a complete replay only if at least **121 seconds** of even the shortest morning call were outside the recording. Pool both evening calls and allow perfect resumption with no delay. At least **61 seconds** still have to fall outside the recording. Conversely, if the recording was only four minutes long, the first call alone could fit it. The script varies the playback rate and time available. These variants make no claim about features of a 1994 service.

**The actual recording length is unknown.** The morning call could include other activity, the caller could hear only part, and a forwarded call need not include any playback. The calculation cannot establish that Simpson heard, or failed to hear, the substance. The most useful next document would be an original service detail showing the function performed and actual recorded duration.

Two separate textual issues surfaced.

1. [November 22](https://walraven.org/simpson/nov22-96.html) 5239–5247 distinguishes Barbieri's local home number from her Florida cellular number. At 6007–6021 counsel describes both 20:58 and 20:59 as going to her home. Simpson expresses uncertainty. [November 25](https://walraven.org/simpson/nov25-96.html) 201–213 calls both destinations cellular, and Simpson agrees. Treating these as the same two entries with one destination each gives no common assignment. The second reading fits [counsel's caveat about missing local records](https://walraven.org/simpson/jan21-97.html) 2416–2428 if the local call would have gone unlisted. The actual rows of exhibits 2216 and 2217 would settle the point. This is principally a discrepancy in the questions.
2. **Two consecutive answers by Simpson** on November 25 at 240–253 concern what he told Walker. He agreed with a multi-part readback including a message about golf, then immediately denied having told her about a long message on that subject. His subsequent answers at 326–370 favor the denial and describe a general greeting about travel. Agreement with a compound question can be imprecise. This is a distinct question from the time of the drive. The public readback alone cannot establish the contents of a recording.

### Additional deposition comparisons

The 69 documents in `more-sources.json` complete the 288-file manifest without overlapping the 219-file list. Eighteen supplied 2,083 eligible passages. I repeated the cross-document search with the same 4,505 passages on the other side. New nearest neighbors were selected among these 2,083 alone. Use the QA environment described above.

```sh
.cache/qa/bin/python witness_search.py --download --index more-sources.json > .cache/extra.jsonl
python3 audit_pairs.py .cache/extra.jsonl
.cache/qa/bin/python context_check.py .cache/extra.jsonl
.cache/qa/bin/python context_check.py --stable .cache/extra.jsonl
```

Of 18,268 additional comparisons, 47 passed the first screen. Seven survived all three changes of context, versus zero after rotation. **All seven still failed manual review.** Two compared cellphone ownership by different people. One compared parking with walking. Three confused speaking during the recital with an earlier invitation, a different speaker or a conversation afterward. The last compared putting toiletries away at a hotel (oj_depo2, 4412–4422) to a golf bag in its cover in a garage (rk_depo1, 6725–6743). The phrase “travel bag” applied to different objects. The new run brings the total queue to 73,382 comparisons. The figures are neither unique claims nor estimates of the accuracy of a witness.

## The ride to Parker Center on June 13

Run `python3 ride.py`. The main value of these 39 passages is to separate the people in a position to know from the people merely repeating questions. Events in Chicago, at the house, in the car and at the station have different witnesses.

**One black bag, two locations.** [Kardashian](https://walraven.org/simpson/rk_depo1.html) 3459–3477 distinguished the shoulder bag from the garment bag he took. [Thompson](https://walraven.org/simpson/jul18.html) 4595–4607 and [Vannatter](https://walraven.org/simpson/mar20.html) 531–537 were asked about the arrival video. [Simpson on January 22](https://walraven.org/simpson/oj_depo1.html) 3747–3789 and [again in court](https://walraven.org/simpson/jan13-97.html) 959–978 put the black travel bag in the trunk on leaving Rockingham. [Vannatter](https://walraven.org/simpson/dec09-96.html) 5041–5047 specified the front passenger floor. Taking both literally requires at least one move, such as during loading. Nobody in these passages describes such a move. [Lange](https://walraven.org/simpson/nov01-96.html) 1120–1139 and 1161–1177 agreed the bag was in Vannatter's car but said he traveled separately and never saw it. The trunk was in the question. The [return video discussion](https://walraven.org/simpson/dec10-96.html), 616–638, identifies the bag on the way back into Rockingham. It cannot locate it in the car earlier.

**Was permission requested?** [March 21](https://walraven.org/simpson/mar21.html) 1924–1927 described voluntary cooperation. Vannatter later explained he inferred permission and did not think he asked (December 9, 5057–5079). Simpson said he would have agreed if asked (January 13, 979–986). These statements can coexist. I drew no legal conclusion. The detective also explained how little detail he remembered about the contents (5089–5149). Lack of recall cannot exclude a phone or charger.

**Two topics on the drive.** Vannatter said a second detective sat beside Simpson and denied discussing where he had been or whether he had gone out for a burger (December 9, 3831–3857). Simpson said he was asked where he had been and volunteered the food stop (January 13, 1035–1045). A question about the burger and a question about whereabouts differ. A [phone discussion recalled elsewhere](https://walraven.org/simpson/oj_depo9.html), 1072–1098 and 1125–1161, and the [recorded reference to the burger](https://walraven.org/simpson/oj-stmnt.html), 456–464, do not establish a conversation in the car.

Simpson also said he kept asking what happened (January 13, 1084–1110). Vannatter denied being asked at the house, on the drive or at the station (December 9, 4107–4145). Listen at **20:31–20:51** in the [public audio](https://drive.google.com/file/d/0B-bEyazi8WAuaVhSNkgzZmwwakU/view). Simpson does say that earlier inquiries had been deferred. After hearing the tape, Vannatter identified himself as both the questioner and the officer responding that they lacked answers (4229–4243). The tape records Simpson reporting prior questions. It cannot replay the prior exchanges. A question directed only to someone else, or a distinction between a general inquiry and a request for details, matters here. The code tests how much depends on reading plural pronouns literally.

**Direction of the Chicago notification.** [February 16](https://walraven.org/simpson/feb16.html) 517–531 stipulates a five-minute call at 06:05 Los Angeles time **from the house to Chicago**. Phillips said he passed the phone to Arnelle (543–563). [Arnelle](https://walraven.org/simpson/jul10.html) 1634–1658, 1682–1701 and 4526–4549 recalled an incoming call first and a handoff. Asked about the bill, she conceded she could have missed an outgoing call (4794–4806). Multiple calls leave open a mistaken association of the handoff. The stipulation establishes direction for one call only. An objection to her description of the words was sustained. Phillips distinguished a reaction to the news from asking how or when it happened (621–639). Neither of those Chicago conversations resolves what happened later in Los Angeles.

## A separate test of memory on Mother's Day weekend

Run `python3 may_trip.py`. A weekend outside the disputed June 12 timeline offers three checks on the same witness's memory. The dates and events are linked by topic, speaker and setting. Each difference has an ordinary explanation. This was a retrospective search, so it cannot estimate an error rate.

* **Purpose of the trip.** At about **21:20** in the [June 13 audio](https://drive.google.com/file/d/0B-bEyazi8WAuaVhSNkgzZmwwakU/view), Simpson mentions a christening. [Day four](https://walraven.org/simpson/oj_depo4.html) 7353–7361 links that label to the Saturday before Mother's Day in Laguna. [Day nine](https://walraven.org/simpson/oj_depo9.html) 5409–5427 expressly allows first communion. [Denise Brown](https://walraven.org/simpson/db_depo1.html) 6231–6250 fixes her son's first communion at May 7. [Simpson on January 10](https://walraven.org/simpson/jan10-97.html) 3580–3599 independently supplies the same kind of occasion after finishing work late. Just three days later the [January 13 transcript](https://walraven.org/simpson/jan13-97.html) 1126–1127 uses “recital” in describing the early morning trip to Laguna. The preceding examination had discussed his daughter's separate June recital. A verbal slip or reporting error could explain the stray word.
* **Arrival time.** On day nine, 5409–5412, he assented to the examiner's approximate 04:00 Saturday arrival. On [November 22](https://walraven.org/simpson/nov22-96.html) 2922–2938, he volunteered 05:30–06:00. The gap is at least 90 minutes. Widen both by 45 minutes and the ranges first touch at 04:45. Do not substitute the time he finished work or the time while still on the road for arrival. Different destinations within Laguna or simple uncertainty can remove the conflict.
* **Who was there.** On day nine, 5351–5363, Simpson doubted Cowlings was at the Browns' on Sunday. [Cowlings](https://walraven.org/simpson/ac_depo3.html) 5288–5348 and 5390–5398 described going to the condo first and meeting the couple at the family home, where he estimated staying about 45 minutes. [Asked again](https://walraven.org/simpson/ac_depo4.html), 1123–1135 and 1193–1203, he confirmed the two locations. The two retellings are from one person. Simpson's answer was tentative and the brief visit could be forgotten.

There are two nearby traps. May 14 was **six** days after Sunday May 8. Counsel said four (November 22, 3252–3266). Simpson answered in terms of the week and described missing that separate occasion. His testimony links it to work for Hertz, which I could not independently verify from a 1994 program. Also, Cowlings later allowed that Simpson might have been considering separation (day four, 4766–4770). Simpson distinguished an initial Saturday conversation from a later agreement (day nine, 5590–5614). Neither is counted as an extra personal discrepancy. This episode shows why a detail can change in the telling even when little in the case depends on it.

## Stockdale, the destination and the two clocks

Run `python3 stockdale.py`. The [January deposition](https://walraven.org/simpson/oj_depo3.html) at 6913–6970 contains an unusually useful geographic question. Counsel read a 19:32 entry to Lomita from Exhibit 40. Simpson doubted that Gretchen Stockdale lived there and hesitated to identify the number. At the [evidentiary hearing](https://walraven.org/simpson/aug08-09.html) at 3028–3032, Stockdale placed **the voicemail company** in Lomita. She retrieved the message the next day. [Simpson in November](https://walraven.org/simpson/nov22-96.html) at 5917–5931 accepted the 19:32 identification. This is convergent evidence for the call match. It cannot by itself verify a subscriber or locate either person.

* **What prompted it?** In January he agreed he had heard nothing since a conversation two or three weeks before June 12. In November at 5989 he tentatively recalled returning a message. The new detail would conflict with the January answer if the message came after that conversation and he counted messages as hearing from her. He never dated the message. His separate answer at 6999–7003 concerns whether she called back **after** June 12. It cannot settle this.
* **When did the service stamp it?** At 2896–2908 Stockdale recalled a 19:35 stamp with no independent clock check. For two whole-minute displays truncated from whole seconds the indicated difference spans 121–239 seconds. If both record the same instant, at least 121 seconds of relative clock error is needed. Allow a minute between the events and that minimum drops to 61 seconds. A sufficiently late stamp can fit with zero clock error. Neither timestamp convention is established here. The test cannot recover a call duration.
* **Which copy?** Compare the assumption about a mini cassette on [August 3](https://walraven.org/simpson/aug03.html) at 2388–2402 with her hearing testimony at 2934–2972, 3085–3099 and 3172–3228. She disputed an interview report describing an only copy. She recalled making a telephone playback recording first and believed she later handed over the regular cassette from the service. She said she taped over the personal copy months afterward. A single service copy can coexist with two recordings. The newspaper wording put to her was only approximately confirmed. This does not establish a verbatim recording or tampering.

The computations test assumptions. The best missing checks are the native call row with field definitions, the service's stamping convention and a dated incoming message. A tentative plan for Monday, conditional on travel, does not conflict with separate testimony about a Wednesday dinner.

## Four pieces from two lists of three

Run `python3 bag_crosscheck.py`. First combine the positive identifications from [James Williams at LAX](https://walraven.org/simpson/mar29.html) and [Jim Merrill at O'Hare](https://walraven.org/simpson/jul13.html). Then compare that reconstruction with [Simpson's four-piece account](https://walraven.org/simpson/nov25-96.html) at 2953–2999 and 4261–4273, after his stated consolidation at the curb.

| Candidate item | LAX check-in | Chicago arrival |
|---|---|---|
| Vuitton garment bag, 1062 | Hanging bag checked. Williams identified his code on the Chicago tag. | Merrill expressly allowed that he could have missed it. |
| Golf bag, 1063 | Checked according to Williams. The surviving tag he was shown for this bag concerned the return trip. | Collected at carousel |
| Black grip or duffel, 1064 | Seen in addition to the two checked bags | Carried off the plane |
| Black O.J.S. suit bag, 1065 | No additional bag reported | Carried off the plane. Merrill recognized the initials. |

The two three-item lists overlap on just two items. Of 81 assignments of those four candidates to checked, carried or absent, one fits both lists of positive sightings. It gives the same split as Simpson. It assumes each bag traveled in one mode, that the grip references match and that the exhibit identifications are sound. Williams described the duffel by type. Merrill described a resemblance. The exercise cannot exclude an extra item outside this list.

Treat either three-item list as exhaustive and no solution survives. Collapse the two garment bags and one item would have to fly both checked and in the cabin. Drop either unique garment observation and a three-item solution becomes possible. Losing one of the shared observations leaves the four-piece result intact. The day on the tag remains a separate issue. This analysis gives no information about contents or what happened before check-in.

Two other details remain in tension for the airport-to-hotel trip. [Simpson's deposition](https://walraven.org/simpson/oj_depo5.html) at 1322–1331 excludes a sedan and at 1394–1395 singles out the grip as the item he was sure he carried to the vehicle. In November he again described a truck but accepted carrying the two checked items. [Merrill in July](https://walraven.org/simpson/jul13.html) at 3375–3387 and 3459–3478 named a Lincoln Town Car and said he took the duffel and garment bag. [His later account](https://walraven.org/simpson/jan08-97.html) at 2050–2089 also has him taking two bags. A handoff is possible. A person waiting beside a vehicle need not have been sitting in it.

**A control on memory.** At 4366–4394 in November Simpson first agreed and then doubted he received Merrill's work number from him. [Merrill's deposition read in December](https://walraven.org/simpson/dec05-96.html) at 1058–1080 explains the distinction. He initially agreed he gave two numbers, corrected the count to three and specified that the office number was on the card. Compare July 3542–3547 and January 2130–2140. Two handwritten additions and a third number already on the card fit both recollections. This does not show what was already in Simpson's travel folder.

## The second Ferrara call and the flight

Run `python3 gate_call.py`. It reads the AA 668 carrier row again, checks 63 passages and reports minutes after 23:00 Los Angeles time. The event is call waiting during the **second** Kaelin–Ferrara conversation, after the trip outside. The earlier analysis of the first conversation concerns a different interval.

| Account | Conversation resumed | Time talking before interruption | Interruption |
|---|---|---|---|
| [Ferrara at trial](https://walraven.org/simpson/mar28.html) 1451–1514, 1851–1891, 2240–2276 | About 23:05 | About 10 minutes | She agreed to about 23:15. |
| [Ferrara at the preliminary hearing](https://walraven.org/simpson/ph_jul05.html) 4495–4557 | Allowed a start as late as 23:15 | About 10 minutes | That combination gives 23:25. She attributed the caller's identity to Kaelin. |
| [Kaelin at trial](https://walraven.org/simpson/mar22.html) 3802–3834 | About 23:15–20, after the car left | 20–25 minutes implied by his two estimates | He thought about 23:40 and identified Simpson. |
| [Kaelin in deposition](https://walraven.org/simpson/kk_depo1.html) 6000–6006, 6035 | Use the trial estimate for comparison | 10–15 minutes, possibly longer | Combining the shorter range with his trial start gives 23:25–35. He said he did not know where the caller was. |

**A fixed clock shift fails.** Ferrara's trial estimates require adding 10–15 minutes to put the callback in Kaelin's range, but adding 25 minutes to match the interruption. The difference between those corrections measures the disagreement in elapsed time. It remains even if both people were using clocks with different offsets. They gave estimates, so an error in remembered duration is a straightforward explanation.

**Test the airport account.** [Simpson](https://walraven.org/simpson/oj_depo3.html) 444–457, 1154–1173 described one call from a gate payphone. He could not recall how he paid. [Park in the civil trial](https://walraven.org/simpson/nov20-96.html) 2270–2276 put arrival around 23:30. [At the criminal trial](https://walraven.org/simpson/mar28.html) 5471–5473, 5668–5674, 7826–7841, 7923–7933 he gave 23:10–15 for leaving, 23:35 for arrival, and accepted 23:38–39 for last seeing Simpson. The first two imply 20–25 minutes, though he also estimated a drive of ten minutes or a little longer. The [earlier hearing](https://walraven.org/simpson/ph_jul05.html) at 1223–1225 and 1316–1318 implies twenty.

* With zero time allowed to reach the gate, 23:15 precedes the two stated curb arrivals by 15 and 20 minutes. Even 23:25 precedes them by five and ten minutes. Instead combine the earliest departure with the short drive and the curb becomes 23:20. This synthetic case permits 23:25. It still misses 23:15.
* A 23:40 call fits the broad interval ending at the recorded 23:45 departure. With two illustrative minutes to reach a phone and three reserved for the call and boarding, last contact at 23:38 allows a 23:40–42 start. At 23:39 it allows 23:41–42. These are sensitivity tests. Gate closure, queueing and walking times are unknown. The disputed date on the baggage tag plays no role.
* [Passenger Valerie](https://walraven.org/simpson/jul13.html) 1920–1926 and 1977–1984 estimated he boarded about 23:40, with Simpson following. [In December](https://walraven.org/simpson/dec11-96.html) 4014–4024 and 4066–4074, the person he placed at a payphone was **himself**. This supplies no independent sighting of Simpson making the call. An unsuccessful attempt from the car is a separate possibility. Simpson was uncertain and Park said he saw no phone use but also described limited observation.

**What was asked?** [Kaelin](https://walraven.org/simpson/kk_depo1.html) 6107–6125 denied questions about the noises. In [January](https://walraven.org/simpson/oj_depo3.html) 925–929 and 946–956 Simpson recalled a general welfare question and no definite reply to it. [In November](https://walraven.org/simpson/nov25-96.html) 3110–3130 he said he asked if Kaelin had found anything or looked around, and that Kaelin said no. He expressly distinguished this from mentioning the noises. A generic question could easily be understood differently by the two men.

There is a trap in searching for the phrase *did you find anything*. At [deposition day five](https://walraven.org/simpson/oj_depo5.html) 2665–2696 the phrase is in **counsel's question** about the next morning's attempted contact from Chicago. Simpson said they never connected before his return. This is a different event and provides no corroboration of the night call. A timestamped public billing exhibit identifying an actual connection would be far more useful than another retelling.

## Who heard what on the way out?

The same script separates direct observations from retellings.

* Park attributed an explanation about oversleeping to Simpson on the intercom in the [grand jury record](https://walraven.org/simpson/gj_pt2.html) 3497–3498, [preliminary hearing](https://walraven.org/simpson/ph_jul05.html) 855–857, [criminal trial](https://walraven.org/simpson/mar28.html) 4361, 4387–4413, 6662–6677 and [civil trial](https://walraven.org/simpson/nov20-96.html) 1842–1858. That is one listener. [Simpson](https://walraven.org/simpson/oj_depo3.html) 1291–1302 allowed a shower reference and denied saying he overslept. See also [February](https://walraven.org/simpson/oj_depo8.html) 3824–3849 and [November](https://walraven.org/simpson/nov25-96.html) 2720–2727.
* [Kaelin](https://walraven.org/simpson/mar22.html) 2827–2829 described a separate conversation with the driver and was unsure who introduced the word. [Simpson](https://walraven.org/simpson/oj_depo2.html) 11760–11770 recalled Kaelin asking him about oversleeping. [Ferrara](https://walraven.org/simpson/ph_jul05.html) 4515–4527 recounted what she heard from Kaelin. Treating these as extra listeners to the intercom would inflate the evidence. These accounts cannot establish whether Simpson actually slept.
* [Park](https://walraven.org/simpson/mar28.html) 5587–5604 put repeated remarks about the heat **before** the cooling, with no further comments afterward. [Civil testimony](https://walraven.org/simpson/nov20-96.html) 2314–2340, 3906–3908 preserves that distinction. [Simpson](https://walraven.org/simpson/oj_depo3.html) 1184–1209 doubted making the remarks and denied being hot. The driver's inability to see whether he was sweating matters. Neither wetness nor a preference about air conditioning establishes a cause.

## Four orders expose a repeated pattern in the shoe records

Run `python3 repeated_orders.py`. Use `python3 vault.py 01 02 03 --download` to fetch and verify the scans. The program checks manually transcribed numbers. A separate reader should compare the scans, particularly the last lines, quantities and the narrow size columns.

**An order can overstate the number of shoes and omit an entire color at the same time.** I compared two Lorenzo orders with size records and tested the resulting pattern on two Lyon orders. On all four, the supplier report looks as if it took the size 12 and 13 details from the last eligible product line and printed them once per product line in the order. Across these examples the line counts are 7, 12, 6 and 6. For San Francisco each repetition has two sizes, giving 37 printed rows across both sizes. The scans do not reveal how the historical software worked.

| Order and location | Product lines | What the report repeats | Sum for size 12 | Size 12 in detail |
|---|---:|---|---:|---:|
| 83584 Burlington | 7 | 1 of 7 brandy | 7 | 2 |
| 83142 San Juan | 12 | 1 of 9 brandy | 12 | 2 |
| 89871 San Francisco | 6 | 2 of 17 olive, plus size 13 at 1 of 17 | 12 | 9 |
| 89870 Costa Mesa | 6 | 1 of 7 olive | 6 | 4 |
| **Selected orders** | | | **37** | **17** |

* [Supplier printout p.462](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=462) has the first two blocks. The [Boston report p.732](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=732) also describes seven size 12s. The [Burlington invoice p.735 and size grid p.736](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=735) match on store, styles and all-size quantities. Seven is the total across sizes for the brandy line alone. The grid shows one black 36810 and one brandy 36826 in size 12. The grid's link is inferred from the accompanying documents. It lacks a clear order number.
* [San Juan's GP-137A p.84](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=84) shows twelve lines totaling 101 pairs. [Invoice 33542, pp.86 and 88](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=86) has eleven lines totaling 94 ordered. The seven-pair 17023 line is absent. Both have nine black and nine brandy Lorenzos **across sizes**. [The field report pp.89–90](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=89) ties the forms by purchase order 56204 and records one of each color in size 12. It explicitly documents the earlier twelve-pair lead. The summary date 10/12/90 differs from the invoice date 08/28/90. Counting only invoiced lines fails to reproduce the twelve repetitions. Another invoice or later activity is possible. [The follow-up pp.212–213](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=212) provides no link to a purchase by Simpson.
* [California p.465](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=465) can now be joined by order number to both invoices and picking tickets. [San Francisco pp.481–482](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=481) shows the six colors in order and the exact size 12 and 13 pattern in the final row. [Costa Mesa pp.505–506](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=505) likewise. Compared with the [store summary pp.41–43](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=41), both size 12 totals agree. San Francisco's ticket has three black and two olive, while the summary has four black and one olive. Inventory changes or records of an exchange could matter. The cause remains unresolved.

The 12 exploratory rules vary the selected line (first, last, all eligible) and the repetitions (once, number of eligible lines, all product lines, total pairs in the last line). Only last × all lines reproduces the style, size, quantity and denominator sequence in all four. These were selected examples with available records. The test cannot distinguish "last" from "highest style code" where they coincide. Simply keeping one instance of every printed row gives only five size 12 units. Even that approach loses the two black Lorenzos in these orders.

**A further test.** For [Charleston order 86769, pp.463–464](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-02/at_download/file#page=463) I count 14 size 12 entries, or 13 omitting the clipped one. The [retailer interview p.117](https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/orenthal-james-simpson-oj-simpson-part-03/at_download/file#page=117) recalls twelve pairs across all sizes. That is a warning against assuming the rule is universal. A full order with fewer product lines than repetitions would challenge it. Check this and the other 16 untested multirow 1990 orders before extrapolating.

The earlier 296 is a sum of printed quantities. The separately reported 299 has yet to be reconciled with original records. Subtracting 20 from either would assume a common population, no other errors and no transfers or returns. None is established. A size run cannot measure the probability that a particular person made a print.

## Does the footwear evidence survive removing the disputed Scull image?

Run `python3 photo_paths.py`. This is a test of the public testimony and exhibit references. I have not inspected the original film, the subscriber's issue or the physical shoes.

[Simpson in November](https://walraven.org/simpson/nov25-96.html) at 8484–8576 acknowledged the resemblance and expressed certainty the pictured shoes were not his. He considered the image fraudulent. At 8590–8602 he attributed his doubt about the pants to the shoes and also mentioned fit. He did not reject all the imagery. At 8751–8802 he accepted the video and the upper-body match in a different photograph. [In January](https://walraven.org/simpson/jan13-97.html) at 3633–3671 he was uncertain about alteration of the later group of images, but explicitly denied wearing the depicted shoes. At 3676–3701 he did not challenge the newspaper's genuineness and said he could not tell what shoes it showed. It would be a mistake to read this as authenticating the footwear.

**Remove Scull entirely.** In [Bodziak's examination](https://walraven.org/simpson/jan16-97.html) at 3462–3543, eight Flammer exhibits reduce to four apparent exposures. The enlargements are not separate observations. Three remain even if the disputed label on the group frame causes us to set that one aside as well.

| Print and enlargement | Roll and frame as reported | What to check |
|---|---|---|
| 2297 and 2298 | Reel 2, frame 4 versus roll 28, frame 4 | Explicitly called the same shot. Only two rolls are described for this sequence. |
| 2299 and 2300 | Roll 1, frame 22 corrected to 24-A | Crop identifies 24-A |
| 2301 and 2302 | Roll 1, frame 27-A | Consistent pairing |
| 2407 and 2408 | Roll 1, 78-A versus 7-A | The 2408 description explicitly links 7-A to both prints. |

**Trace the claim that predates the murders.** [Flammer](https://walraven.org/simpson/jan14-97.html) at 2081–2115, 2291–2378, 2473–2539 connected the November 1993 *Buffalo Bills Report*, section one page 19 (2317), to his darkroom print of frame 7-A and the later exhibit 2329. The text also renders the number as 75. [Richards](https://walraven.org/simpson/jan16-97.html) at 2960–2998, 3018–3042 and 3257–3259 described examining the original negatives, including 7-A, and reported no discernible alteration. He acknowledged judgment calls about scratches at 3153–3168. [Bodziak](https://walraven.org/simpson/jan16-97.html) at 3705–3722 had not been furnished a black-and-white still of the newspaper picture. The link between those two roles depends on the identification of the source frame.

Assuming contiguous integer labels, 7, 24 and 27 fit in the 27 shots attributed to roll one. Neither 75 nor 78 can fit beside 24 and 27. Exhibit 2329 is sixth in the run 2324–2353. If prints were numbered in exposure order from roll one, frame 7 at position six implies a start label of 2. Sequential exhibit numbers alone cannot prove exposure order. Physical edge markings and a subscriber copy are the tests that could settle this. Treat the frame conflicts as possible transcription errors.

**What could still explain this?** [Groden](https://walraven.org/simpson/jan06-97.html) at 1130–1138 maintained his Scull opinion but at 1850–1866 said authentication and a proven identification would affect his overall conclusion. [Richards](https://walraven.org/simpson/jan14-97.html) at 3755–3766 disagreed about alteration. The code enumerates the smallest sets of assumptions whose failure would remove both lines of support for wear of the style. A problem unique to Scull leaves Flammer. A common classification error can affect both. The newspaper is another use of a Flammer exposure. Even a sound publication date cannot by itself verify fine shoe details in a later enlargement.

**Why the color matters.** At 3749–3755 Bodziak described characteristics shared by the brand and style and classified the shoes as black. At [November 21 lines 2658–2660](https://walraven.org/simpson/nov21-96.html) he declined to establish size 12 from the photograph to the requested degree of certainty. [Simpson](https://walraven.org/simpson/oj_depo2.html) 7172–7186 said most of his shoes were size 12. Assuming that size and black Lorenzo, the listed Bloomingdale's candidates were invoiced **153 and 230 days** before the November 1991 charge. The attractive 17-day link is brown. The record supports a challenge to Simpson's denial of wearing the pictured style. It cannot identify an individual pair, its owner in June 1994, the color of the footwear that made the impressions, or who made them.

## Which top did Simpson mean?

Run `python3 wardrobe.py`. The most direct personal discrepancy in this follow-up is the change in Simpson's account of the exercise video wardrobe. The shoot ended May 27, 1994, sixteen days before the murders.

| Account | What he recalled |
|---|---|
| [Deposition day five](https://walraven.org/simpson/oj_depo5.html) 1132–1167, 1176–1183 | Denied owning dark sweatsuits, defined them in conventional terms, recalled shorts tentatively and believed he gave the wardrobe back. He allowed uncertainty about other athletic pants. |
| [November 25, 1996](https://walraven.org/simpson/nov25-96.html) 8141–8213, 8232–8245, 8284–8312 | Faced with exhibit 2219, he denied requesting the outfit, taking it or returning it. He acknowledged wearing the depicted clothing. |
| [January 13, 1997](https://walraven.org/simpson/jan13-97.html) 3392–3451 | Now recalled requesting and keeping a cashmere top. He also mentioned a prior similar top, expressed uncertainty whether someone else took it and denied receiving a cotton top or bottom from the stylist. |

**The stylist identified three different referents.** In [December](https://walraven.org/simpson/dec04-96.html) at 3773–3811 Leslie Gardner recalled hearing about a worn earlier cashmere garment and obtaining a replacement. In [January](https://walraven.org/simpson/jan14-97.html) at 3161–3236 she said the replacement was the wrong size, went back to New York and was never used. She denied a request to keep that top. She identified the photographed jacket in 2219 and 2226 as a local purchase in cotton fleece, which in her usage could include a blend. She identified the pants in 2219 and 2220 as Reebok. Separate exhibit 770 was also discussed. She did not know the exact fiber proportions.

Assume her garment identifications and return account. Of those three candidates, only the older garment can fit a memory of keeping cashmere. That still leaves the claimed connection to the photograph unexplained. An answer about taking a whole outfit could differ from one about keeping a single item. [Gardner](https://walraven.org/simpson/dec04-96.html) at 3919–3921, 3979–4017 and 4111–4131 said the used clothes were left at the house and never returned to her. She did not see every crew member leave and did not know who ultimately kept them. Both use and nonuse of the fleece on June 12 remain possible.

**Do the evening descriptions fit?** [Kaelin](https://walraven.org/simpson/nov19-96.html) at 1428–1448 and 3074–3076 recalled dark sweats at the early conversation and after the food trip. [Simpson](https://walraven.org/simpson/oj_depo3.html) at 6794–6798 said he still had on the recital clothes at that conversation, then changed. He put himself in blue golf pants and a blue warm-up for the food trip [on January 13](https://walraven.org/simpson/jan13-97.html) at 613–624. Kaelin allowed dark blue or black and could not identify material at the [preliminary hearing](https://walraven.org/simpson/ph_jul05.html) 2673–2693. He described a white zipper in [deposition](https://walraven.org/simpson/kk_depo2.html) 2843–2853. Gardner denied white piping or striping along the zipper at 4137–4151 in December. Zipper color and adjacent trim are distinct. Neither a match nor an exclusion follows from that distinction.

**A separate disagreement about the conversation.** Simpson denied telling Kaelin he wanted time with his children that evening at 6736–6753. [Kaelin on March 27, 1995](https://walraven.org/simpson/mar27.html) at 2987–3002 recalled a complaint about seeing his daughter. That predates his civil testimony using the term *hardball*, which he acknowledged omitting in two early hearings. The gist and the exact word have different histories. [Simpson](https://walraven.org/simpson/oj_depo9.html) at 7662–7677 recalled giving flowers and posing for a photo outside. Wanting additional time and already having seen her can coexist. This cannot establish motive.

**A check where the witnesses agree.** [Simpson](https://walraven.org/simpson/oj_depo3.html) 7618–7636 and 7754–7780 and [Kaelin](https://walraven.org/simpson/kk_depo1.html) 3363–3399 distinguish two twenties. The second went to the meal, with the change back to Kaelin. [Williams](https://walraven.org/simpson/mar29.html) 5039–5053 described taking a twenty and returning two fives at the airport. [Park](https://walraven.org/simpson/nov20-96.html) 2412–2416 recalled a percentage added to the bill. Every possible meal price from one cent through $19.99 leaves the first twenty available and a $10 tip under those assumptions. The model cannot track the physical bill. This agreement is excluded from the discrepancy count.

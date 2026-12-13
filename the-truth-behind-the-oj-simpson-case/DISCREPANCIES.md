# Thirty discrepancies in the Simpson record

**Six within Simpson's accounts, nine between his account and other witnesses, fifteen elsewhere.** These are 30 distinct questions selected for review. Related questions share sources. They do not represent 30 independent observations, 30 proven falsehoods or a measure of guilt. Some were litigated at the time. Originality here concerns the checks, the combinations of sources and the tests of alternative readings.

Each number counts a subject once, even if multiple witnesses repeat it. I include changed estimates, qualified answers, conflicts under stated assumptions and differences between audio and public text. I group multiple estimates of one event together. I exclude automated flags without contextual support, uncertainty alone, explanatory alternatives and mere errors in date arithmetic in a question. The list is a research judgment, not an exhaustive census of the case.

See the [research notes](README.md) for the source links, date conventions, model assumptions and commands. The code column links to the supporting passages, usually in the CITES table at the top. Numbers in that table refer to HTML source lines. Use `python3 archive.py oj_depo8 1294 1306`, for example. Run `python3 ledger.py` to check the index, text hashes and passage markers. Inspection of the audio, scans and interpretation remains essential.

## Within Simpson's accounts

| ID | Question | Evidence and limitation | Code |
|---:|---|---|---|
| 1 | When did he notice blood at home? | [Interview](https://walraven.org/simpson/oj-stmnt.html) 509–515 puts bleeding before the trip to the Bronco. [Day three](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-3/#u-1057402) puts the kitchen afterward. [Day eight](https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-8/#u-1077960) links the recollection to the counter and finger. He could have bled before noticing it. | [reversal.py](reversal.py) |
| 2 | What did he retrieve? | The interview names the phone. He later specified a case or accessories and said the handset was already packed. Shorthand could explain it. Same episode as 1. | [reversal.py](reversal.py) |
| 3 | When did he call Barbieri from the car? | He acknowledged changing the post-recital drive account. The sole later mobile pair at 22:03 falls after the meal under the call reconstruction. Similar afternoon pairs could have been conflated. No location fix. | [episodes.py](episodes.py) |
| 23 | What did he say he told Walker? | [November 25](https://walraven.org/simpson/nov25-96.html) 240–253. He accepted a readback mentioning a long message about golf, then immediately denied that detail. The first question was compound. The recording length is unknown. | [voicemail.py](voicemail.py) |
| 28 | Why go to Laguna in May? | Christening, communion and once recital. The family account supports first communion on May 7. A slip or a transcript error is plausible. | [may_trip.py](may_trip.py) |
| 29 | When did he arrive there? | He accepted a suggested 04:00 and separately volunteered 05:30–06:00. Both are estimates. The minimum 90-minute gap depends on matching the arrival points. | [may_trip.py](may_trip.py) |

## Between Simpson and other witnesses

| ID | Question | Evidence and limitation | Code |
|---:|---|---|---|
| 4 | What was Kaelin doing in the kitchen? | Simpson described a cupboard search. [Kaelin](https://walraven.org/simpson/kk_depo1.html) 5291–5337 denied it. His brief view could miss a small gesture by Simpson. | [reversal.py](reversal.py) |
| 14 | Was a bag still behind the Bentley? | Simpson described moving both to the entry before the kitchen. Kaelin described seeing one by the car afterward. Another object or move would reconcile the accounts. | [satchel.py](satchel.py) |
| 15 | Was it Exhibit 899? | Simpson tentatively accepted it. Kaelin and Park rejected it. Distance and prior photos complicate identification. No inference about contents. | [satchel.py](satchel.py) |
| 17 | Return from Chicago | Simpson placed a change into dark trousers at the hotel. Two witnesses recalled jeans later. A later change or mistaken fabric identification remains possible. | [return_flight.py](return_flight.py) |
| 18 | Outbound to Chicago | Simpson and two witnesses recalled jeans. Valerie later ruled them out, having previously allowed light blue. | [return_flight.py](return_flight.py) |
| 24 | Where was the black travel bag on June 13? | Simpson placed it in the trunk at loading. Vannatter specified the front passenger floor. A move between those moments could reconcile both. Lange rode separately. | [ride.py](ride.py) |
| 25 | Did Simpson ask what happened? | Simpson described repeated inquiries. Vannatter denied being asked. The recorded statement reports earlier questions. It cannot establish who heard them. | [ride.py](ride.py) |
| 26 | Did they discuss the preceding evening in the car? | Simpson said the officers asked his whereabouts and he volunteered the food stop. Vannatter denied the discussion. A second detective was present. | [ride.py](ride.py) |
| 30 | Was Cowlings at the Browns' on May 8? | Simpson doubted it. Cowlings described the two locations and a visit of about 45 minutes. An easy detail to forget. | [may_trip.py](may_trip.py) |

## Other testimony, records and public transcripts

| ID | Question | Evidence and limitation | Code |
|---:|---|---|---|
| 5 | Chicago gate time | Pilot 04:41 versus carrier 05:41. His tentative UTC reading fits daylight time. | [flights.py](flights.py) |
| 6 | Outbound tag date | June 13 as read would put the outbound arrival after the return tag. The field meaning needs verification. | [flights.py](flights.py) |
| 7 | Page to callback | Park's estimated five minutes versus 513 seconds between recorded starts. One fixed watch offset cannot fix an interval. | [driver.py](driver.py) |
| 8 | Conversation after noises | Kaelin's two to three minutes versus Ferrara's roughly ten. The additional driveway alignment depends on matching sightings. Counted together. | [driveway.py](driveway.py) |
| 9 | Restaurant register date | Two dates were read for checkout. June 13 fits the stated 74 minutes on the same clock. This need not be the real departure date. | [receipts.py](receipts.py) |
| 10 | National size 12 totals | 292 in the leads, 296 from supplier rows, 299 in a later report. Different populations are possible. [Corrected breakdown](split_models.py) supersedes four earlier style readings. | [reconcile.py](reconcile.py) |
| 11 | California retail comparison | Supplier rows imply 18 olive pairs at two stores versus 13 mixed pairs in store records. Three sales precede 1991. Matching orders to receipts is conditional. | [retail.py](retail.py) |
| 12 | One Chicago booking call? | 08:24 ticket activity and a reported 08:27 hotel entry straddle a separate 08:25 contact. Clock offsets, line arrangements or separate transactions matter. | [bridge.py](bridge.py) |
| 13 | Phone qualification missing | A short comment after the phone reference is audible on the public copy and appears in civil examination. It is missing from one public transcript. | [order_audio.py](order_audio.py) |
| 16 | Missing recital exchange | Audio around 18:04–18:21 changes the possible subject of the closet answer. Both recognition models use the same copy. | [recital.py](recital.py) |
| 19 | Instruction at the house | Thompson understood a handcuff instruction. Vannatter said he requested detention. Thompson was unsure of the exact words. | [return_flight.py](return_flight.py) |
| 20 | When were the glasses picked up? | De Bello's 21:00–21:15 versus Crawford's search during the stipulated 21:37 call. At least 22 minutes if taken literally. | [two_calls.py](two_calls.py) |
| 21 | Return from dinner | Kaelin estimated parting at 21:40–45 before calling his friend. The entry is 21:37. He revised his estimate after seeing the record. | [two_calls.py](two_calls.py) |
| 22 | Where did two calls go? | Counsel described 20:58 and 20:59 as going to a home number, later to a cell. Simpson was initially uncertain. The underlying rows would help. | [voicemail.py](voicemail.py) |
| 27 | Who called first from Chicago or the house? | Arnelle recalled an incoming call first. Phillips described handing her the phone on the stipulated outgoing call. She allowed a memory error. Multiple calls could explain it. | [ride.py](ride.py) |

## Exclusions that matter

The golf bag tag fits the later plane. A voice mailbox entry cannot identify who listened. No itemized receipt connects a particular shoe model to the New York charge. The bag inspection accounts can agree that permission was never explicitly requested. None enters the count. Neither the number of matches nor the number of publications is evidence of guilt.

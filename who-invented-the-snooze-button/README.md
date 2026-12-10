# Who invented the snooze button?

This investigation follows one mechanical question. After a sleeper stops a ringing alarm, does that action start a delay after which the clock sounds again? Patent disclosures, surviving objects and products offered for sale answer different historical questions.

## Reproduce the research

Use Python 3.8+ and curl. Scripts write public source material to a local hidden cache. They require no accounts. The patent search returns family representatives chosen by the live index. The explicit publication numbers below keep the source checks repeatable if that index changes.

### European patent title pages

Run the following command and open the four single-page PDFs in `.cache`. The script follows the public DPMA viewer and keeps its temporary cookies for one document only.

```sh
python3 facsimiles.py DE000000266511A FR000000471689A AT000000068842B FR000000370841A
```

- DE 266511 names Robert Türck of Zürich. Protection began April 22, 1913. The issue stamp reads October 27, 1913. Page 1 describes the manual stop and how the clock movement releases the bell for another call.
- FR 471689 names August Federer. The line immediately below the grant and publication dates says that the April 21, 1913 German application was made in Mr. Türck's name. AT 68842 names Federer in Basel and claims that German priority. Their respective contributions to the mechanism remain unknown.
- FR 370841 names **Martin Krimnitz and Ernst Wüsthoff** together, whereas the French Google Patents record credits only Krimnitz. They filed on October 26, 1906. The patent was granted January 4 and published February 20, 1907. Page 1 describes the clock's star wheel stopping the striking and releasing it again, with a quarter hour given as an example. The two men describe the multiple calls as something hotels customarily offered. The British abstract independently describes the timer-driven star wheel in GB190624014A. This design documents an early quarter-hour repeat. The time train initiates the pauses.

### A selectable delay before the GE Snooz-Alarm

```sh
python3 patents.py US2216523A --match 'four minutes|Figures 6 and 7|temporary shut'
```

Max Schlenker of Peru, Illinois, assigned his alarm-clock invention to General Time Instruments Corporation. Filed June 17, 1938 and granted October 1, 1940, US 2216523 describes pushing knob 39 to silence the bell for an adjustable interval. His example is four minutes. The clock releases the bell again and the sleeper can repeat the action while power remains in the alarm spring. This is evidence of a design, and retail availability remains unverified. Compare Trautman's earlier push-and-release action using `python3 patents.py US871900A --match 'sleep again'`.

### Search the trade press for Trautman

```sh
python3 trade.py
```

This downloads the public OCR of five holdings of the *Jewelers' Circular and Horological Review* (volume 54 and the two parts each of volumes 56 and 57). It prints every hit for the surname pattern and the patent number. The one surname hit in these files is E. Trautman, an Arizona optician and jeweler. None identifies a seller of Charles G. Trautman's Chicago alarm. A missing volume, bad OCR and advertising under a trade name all limit the result.

### Screen earlier patents by mechanism

```sh
python3 patents.py --query G04B23/10 --before 19070527
python3 patents.py --query G04B23/03 --before 19070527
```

The first classification covers repeats, pre-signals and changes in volume. The second covers alarm-stop arrangements and contains Trautman's reference design when the cutoff includes his filing date. Inspect the full descriptions and scans before interpreting a hit. Some notices provide only an abstract or a title, and some historic records lack reliable date fields.

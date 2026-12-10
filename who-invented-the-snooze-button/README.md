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

### French handwritten applications before 1902

Search the French patent office's catalogue and download individual manuscript leaves from its public viewer. The commands number leaves from one and print a permanent link for each image.

```sh
python3 french_index.py réveil réveille-matin > /tmp/wonder-reveil.tsv
python3 french_scans.py 465546 2 3 4 --size 3200
python3 french_scans.py 593225 2 3 --size 2600
python3 french_scans.py 612310 2 3 --size 2600
python3 french_scans.py 632122 2 3 --size 2600
python3 french_scans.py 675015 2 3 --size 2600
python3 french_scans.py 691756 3 4 --size 2400
```

The two title searches returned 461 distinct shelfmarks together. The following are readings of six selected original specifications. Patent titles alone cannot distinguish these mechanisms.

| Filing | What initiates the second call |
| --- | --- |
| [Philibert-Antoine Bally, May 25, 1853, no. 16482](https://archives.inpi.fr/brevets?detail=465546) | Leaf 2 says the chimes can repeat at short intervals fixed beforehand on the clock dial. Leaves 3–4 describe clockwork including a Maltese cross and detents. This reading concerns the original application. The dossier also contains later additions. |
| [Paul Irsa, March 21, 1876, no. 111999](https://archives.inpi.fr/brevets?detail=593225) | Leaf 2 specifies a second alarm five to six minutes after the first. Leaf 3 describes the automatic stop and release as the disk advances. The ordinary silence button is mentioned separately. The manuscript signature supplies the first name omitted from the catalogue heading. |
| [Bineaud, November 5, 1879, no. 133537](https://archives.inpi.fr/brevets?detail=612310) | Leaf 3 specifies a first hammer starting, for example, five or ten minutes **before** the desired time. The second hammer starts at the desired time as a lever drops into a notch. The hammers can strike different bells. |
| [Léon Maurel, January 29, 1881, no. 140836](https://archives.inpi.fr/brevets?detail=632122) | Leaf 3 describes a ratchet stopping the hammer and the hour wheel releasing it again, with ten minutes given as an example. |
| [Arthur Runge, February 27, 1886, no. 174442](https://archives.inpi.fr/brevets?detail=675015) | Leaf 3 describes the two notches that control an automatic pause. Their relative positions set its duration. This corroborates the earlier team's reading of the Dresden design. |
| [Louis-Ambroise-Antonin Petit, November 27, 1888, no. 194367](https://archives.inpi.fr/brevets?detail=691756) | Leaf 3 describes recurring rings at regular intervals from the time set, with five minutes as an example. The sleeper's intervention ends the sequence. |

These manuscripts document timed repeat alarms in the nineteenth century. A short repeat interval, a silence control and the word *répétition* can all be present even when the clock starts its next interval automatically.

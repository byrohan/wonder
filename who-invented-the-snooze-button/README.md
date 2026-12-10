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

### Contemporary ads and patent notices

`period_pages.py` additionally requires [pypdf](https://pypi.org/project/pypdf/). It saves the original PDFs by filename and reports one-based PDF pages. The complete three-volume *Keystone* search downloads about 2 GB. The dated ad links below can also be opened directly.

```sh
python3 period_pages.py jan --page 49 --pattern 'alternately for 15'
python3 period_pages.py apr --page 407 --pattern '855,775'
python3 period_pages.py jan apr nov --pattern 'tra[uon]tt?ma[nm]|87[1il][,. ]*9[0o][0o]'
python3 period_pages.py ingham --page 3
```

- Western Clock Manufacturing Company’s ad for the **Alternating**, at printed p. 88 (PDF p. 49), specifies a 20-second interval over a total run of 15 minutes. The company also advertised this schedule in September 1906. Its 1907 catalog lists a separate shutoff. The period evidence establishes a commercial automatic alarm before Trautman filed and distinguishes its two time values from a 20-minute nap. The ad carries a patent-pending notice without a number. [January 1907 ad](https://pubs.nawcc.org/images/stories/Keystone/Full_PDFs/Vol28_Jan-Mar1907.pdf#page=49) · [September 1906 ad](https://clockhistory.com/0/document-1614-1.html) · [1907 catalog, p. 17](https://clockhistory.com/0/document-5491-1.html)
- The same trade journal later reported William S. Hawthorne’s repeating alarm patent 855775, assigned to Western Clock Manufacturing Company. This identifies an independent contemporary inventor and shows that the journal covered competing mechanisms. The ad does not establish a patent-to-model match. Searching all three parts of the journal's 1907 volume 28 yielded zero text matches for the Trautman surname variants or patent number, across 333, 833 and 260 PDF pages respectively. OCR quality and the publication window limit this negative result. [Patent column, PDF p. 407](https://pubs.nawcc.org/images/stories/Keystone/Full_PDFs/Vol28_Apr-Oct1907.pdf#page=407) · [Hawthorne patent](https://patents.google.com/patent/US855775A/en)
- A July 27, 1950 *Ingham County News* photograph and caption describe GE's **Repeater** as waking the owner at the same time every morning. The photograph is on p. 3, below the county fair item, under “Well Timed.” The August 1950 *Radio & Television Retailing* announcement prices the Repeater at $7.95. These are dated commercial records for a GE alarm whose distinguishing feature was its daily reset. [July newspaper photograph](https://www.cadl.org/lhonline/ICN1950-07-27.pdf#page=3) · [August trade notice](https://www.worldradiohistory.com/Archive-Radio-Retailing/50s/Radio-Retailing-1950-08.pdf#page=64)
- Herman D. Parks filed GE's twenty-four-hour alarm patent in 1949. John R. Gummersall Sr.'s 1953 application names Parks's patent as the type of electric clock to which he adds his auxiliary, manually rotated short-delay control. The 1957 GE application by Robert L. Boyles and William C. Wingler names Gummersall. This documents what the inventors cited. Neither a license from Gummersall nor the individual designer of model 7H241 has been verified in those sources. [Parks](https://patents.google.com/patent/US2583794A/en) · [Gummersall](https://patents.google.com/patent/US2702450A/en) · [Boyles and Wingler](https://patents.google.com/patent/US2946182A/en)

### Push-button stops and the length of Trautman's delay

```sh
python3 french_scans.py 804822 4 5 --size 2400
python3 french_scans.py 816818 3 4 5 --size 2400
python3 period_pages.py trautman --page 3
```

- Adolf Hummel's 1899 French application 291604, leaf 5, combines a once-daily cam with a self-clearing alarm stop and includes push-button variants. A January 4, 1900 German trade report describes his commercially offered *Universal-Wecker* in the same terms. It names the Hamburg-Amerikanische Uhrenfabrik of Schramberg as the seller. The report gives no patent number. In February 1900 that company itself filed French application 297050 for an instantaneous, one-handed vertical-pressure stop. Its leaf 5 expressly requires returning the lever to its original position by hand for a new alarm. The company's patent and Hummel's application describe different reset operations. [Hummel application](https://archives.inpi.fr/brevets?detail=804822) · [Trade report](https://epilog.de/universal-wecker.verkehrszeitung-und-industrielle-rundschau.1900) · [Company application](https://archives.inpi.fr/brevets?detail=816818)
- On the first and second drawing sheets of Trautman's patent, compare ratchet 11 on arbor 12 with pawl 13 on the freely pivoting lever 8. The specification gives the release condition as the lever clearing the escapement arm. Converting a guessed tooth count into minutes would additionally require that angular travel and the arbor's rotation period. An hourly arbor would take ten seconds per degree. The patent supplies no dimension for the required angle. [Original specification and drawings](https://patentimages.storage.googleapis.com/b3/63/83/420ca66ebf700f/US871900.pdf)

### Schlenker's two different alarms

US 1967995, filed July 3, 1933 by Max Schlenker for Western Clock Company, explains that a brief first alarm stops automatically and a longer call follows, with ten minutes as an example. Westclox's 1935 catalog, p. 4, advertises this pattern on the Siesta model and separately describes its push-in shutoff. Five years after his 1933 filing, Schlenker filed US 2216523 for General Time Instruments Corporation. Its knob 39 silences a ringing alarm for a user-adjustable interval. The patent describes pushing it for a temporary stop and pulling it for permanent silence. The Siesta catalog documents the earlier commercial feature. A product using the 1938 mechanism still needs identification. [1933 filing](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/1967995) · [1935 catalog, p. 4](https://clockhistory.com/0/document-4232-1.html) · [1938 filing](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/2216523)

Use the original-grant option to reproduce the US findings directly from the USPTO, including when searchable HTML is unavailable. The PDFs can be opened in any PDF reader. The optional Swift command uses Apple's Vision framework to transcribe image-only pages on macOS. OCR can split words or interleave columns. Check the photographed page before quoting it.

```sh
python3 patents.py US1967995A US2216523A --us-scan
swift ocr_pdf.swift .cache/US1967995A.pdf 4 4
swift ocr_pdf.swift .cache/US2216523A.pdf 4 7
```

The same official-grant method works with `US871900A`, `US2583794A`, `US2702450A` and `US2946182A`. To check the 1950 newspaper caption by OCR on macOS, first run `python3 period_pages.py ingham --page 3`, then `swift ocr_pdf.swift .cache/ICN1950-07-27.pdf 3 3`.

The INPI title catalogue also identifies an 1891 design named *Le Récidiviste*. The available negative reproductions are hard to read. The double-start title alone cannot establish what starts the second alarm. A clearer copy of leaves 3–5 or contemporary operating instructions would help resolve this candidate. [Diette fils et Hour, French patent 216968](https://archives.inpi.fr/brevets?detail=720672)

### GE announced availability before a first sale can be dated

```sh
python3 trade.py --pages --pattern snooz sim_jck_1956-02_126_5
python3 trade.py --pages --pattern snooz sim_hardware-age-home-improvement-market_1956-02-16_177_4
```

The February 1956 *Jewelers' Circular-Keystone*, vol. 126 no. 5, printed p. 120 (scan leaf 137), pictures GE-Telechron's gray Snooz-Alarm and describes it as “soon to be available,” with a retail price under $10. The February 16 *Hardware Age* notice uses the same product photograph and describes the button and two approximately 15-minute extensions. Their shared photograph suggests that both editors had the same publicity material. The first item has month-level dating. Together they establish trade publicity by February and leave the date of the first completed retail sale open. [Jewelers' Circular-Keystone, p. 120](https://archive.org/download/sim_jck_1956-02_126_5/page/n137.jpg) · [Hardware Age, p. 214](https://archive.org/download/sim_hardware-age-home-improvement-market_1956-02-16_177_4/page/n213.jpg)

### Where the June 8 date circulated

The English Wikipedia page *1956 in science* first used the word “snooze” in a revision dated October 8, 2019. Its newly added entry assigned June 8 to GE's introduction and cited the Telechron collector page. The separate *1956* article already included the June 8 claim in a March 2006 revision. An April 2009 Dartmouth class newsletter repeated it on p. 6 and explicitly asked for confirmation. These documents trace the claim's circulation. None is a release notice from 1956. [2006 revision](https://en.wikipedia.org/w/index.php?oldid=45721552) · [Dartmouth class newsletter, p. 6](https://1956.dartmouth.org/s/1353/images/gid310/editor_documents/apr09.pdf#page=6) · [2019 insertion](https://en.wikipedia.org/w/index.php?diff=920238198&oldid=920096248)

```sh
python3 date_claim.py
```

The default query checks the visible revisions of the science page in chronological order. An optional article title and starting timestamp allow a bounded search. The exact insertion date on the separate year page remains open.

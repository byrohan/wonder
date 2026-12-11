# Who identified the shooter in the 2001 Nepal palace massacre?

## Witnesses and the publication trail

Four people in the published inquiry excerpts describe Crown Prince Dipendra shooting at a person inside the gathering. The passages appear under Shoba Shahi, Paras, Prerana and Kumar Gorakh. They are distinct speakers in the same inquiry, with one publisher choosing and translating the excerpts. This count applies to the twelve named family or guest accounts on two pages. It cannot measure independence between their recollections or identify who witnessed each death. [Nepali Times no. 48, printed pp. 4–5](https://archivenepal.s3.amazonaws.com/digitalhimalaya/collections/journals/nepalitimes/pdf/Nepali_Times_048.pdf#page=4)

The coding rule requires an account to connect the identified person to shooting at a human being. Five other accounts identify the prince and describe sounds or injuries. Two describe injuries. One explicitly relays the identification from another speaker. For that last case, the print on p. 4 names Paras as Helen Shah’s source. See W02 and W04 together. Each classification concerns the words in this excerpt. Read the facing pages before generalizing to a person's entire testimony. [Nepali Times, p. 4](https://archivenepal.s3.amazonaws.com/digitalhimalaya/collections/journals/nepalitimes/pdf/Nepali_Times_048.pdf#page=4)

Rajiv Shahi publicly attributed the killings to Dipendra before the inquiry reported. Two broadcasters carried his words on June 7 and 8. They share an identification passage and a passage describing how Shahi heard that the king had been shot. The later inquiry excerpt lists him as Rajeev Shahi and distinguishes his tending the fallen king from seeing the crown prince return. Repeating the broadcast or the inquiry account adds no new witness. [CNN transcript](https://transcripts.cnn.com/show/lt/date/2001-06-07/segment/15) · [ABC AM transcript](https://www.abc.net.au/am/archive/articles/2001/06/08/s309965.htm) · [Nepali Times, p. 5](https://archivenepal.s3.amazonaws.com/digitalhimalaya/collections/journals/nepalitimes/pdf/Nepali_Times_048.pdf#page=5)

## Reproduce the locator checks

From this directory, with Python 3.11+ and curl installed, run

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python audit.py witnesses
.venv/bin/python audit.py press
```

The first run downloads the public sources into the ignored `.sources/` directory. The studies check 12 and 8 passage locators respectively. For each row the program retrieves the document, checks the edition digest for a PDF, and requires exactly one matching word sequence on its specified page or HTML document. A digest and word count identify a passage without redistributing it. In the press study B03/B04 share a digest and B05/B06 share another. The counts are passages per human-assigned category. The program cannot judge whether testimony is true.

Add `--show` to inspect local text around a match. The JSON under `studies/` gives the person, interpretation and source for every row. `sources.json` identifies the editions. PDF columns and captions can extract out of reading order. When in doubt, open the linked print page. A rerun with a different source edition or a changed web page can fail explicitly. No source documents are committed.

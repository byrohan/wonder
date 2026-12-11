"""Full-text scan of recent arXiv papers for any mention of Alcor, Mizar or the companion's identifiers.

Gaia DR4 came out on 2 December 2026, so a competing report would be days old and not yet in SIMBAD,
VizieR or ADS full text.  This lists every arXiv paper submitted since 25 November 2026 that matches one
of a dozen queries (Gaia DR4 in title or abstract, Alcor, Mizar, ultracool or brown-dwarf companions,
the Ursa Major group), downloads those whose subject could bear on the object, and searches every page.

Run with `python -I` semantics in mind: the PDFs are untrusted input and are only parsed for text.
Output: out/novelty/recent_arxiv_fulltext_scan.csv (one row per paper scanned).
"""
import os, re, csv, json, time, subprocess
import xml.etree.ElementTree as ET
import requests
from pypdf import PdfReader

HERE = os.path.dirname(os.path.abspath(__file__))
D = lambda *p: os.path.join(HERE, "..", *p)
H = {"User-Agent": "Mozilla/5.0 (research script)"}
NS = {"a": "http://www.w3.org/2005/Atom"}
SINCE = "2026-11-25"
QUERIES = ['abs:"Gaia DR4"', 'abs:"Gaia Data Release 4"', 'ti:"Gaia DR4"', 'ti:"Gaia Data Release 4"', 'all:Alcor', 'all:Mizar',
           'abs:"ultracool" AND abs:Gaia', 'abs:"L dwarf" AND abs:companion', 'abs:"brown dwarf" AND abs:"wide" AND abs:companion',
           'abs:"Ursa Major" AND abs:"moving group"', 'abs:"common proper motion" AND abs:"brown dwarf"', 'abs:"benchmark" AND abs:"brown dwarf" AND abs:Gaia']
SUBJECT = re.compile(r"Alcor|Mizar|80 UMa|zeta UMa|ζ UMa|Ursa Major|ultracool|ultra-cool|brown dwarf|L dwarf|L-dwarf|substellar|wide binar|wide compan|"
                     r"common proper motion|nearby stars|100 pc|solar neighbo|nearest stars|main sequence", re.I)
TARGET = re.compile(r"Alcor|Mizar|80 UMa|g UMa|HD ?116842|HIP ?65477|1565090038328509696|zet(a)? UMa|ζ UMa|HD ?116656")


def listing():
    seen = {}
    for q in QUERIES:
        for start in (0, 200, 400):
            for _ in range(4):
                try:
                    r = requests.get("https://export.arxiv.org/api/query", headers=H, timeout=120,
                                     params=dict(search_query=q, start=start, max_results=200, sortBy="submittedDate", sortOrder="descending"))
                    if r.status_code == 200 and "<feed" in r.text: break
                except requests.RequestException:
                    pass
                time.sleep(5)
            ent = ET.fromstring(r.text).findall("a:entry", NS); time.sleep(3.2)
            rows = [dict(id=e.find("a:id", NS).text.split("/abs/")[-1], date=e.find("a:published", NS).text[:10],
                         title=re.sub(r"\s+", " ", e.find("a:title", NS).text), abs=re.sub(r"\s+", " ", e.find("a:summary", NS).text)) for e in ent]
            new = [p for p in rows if p["date"] >= SINCE]
            for p in new: seen.setdefault(p["id"], p)
            if len(new) < len(rows) or not rows: break
    return seen


def main():
    seen = listing()
    sel = [p for p in seen.values() if re.search(r"Gaia (DR4|Data Release 4)", p["title"]) or SUBJECT.search(p["title"] + " " + p["abs"])]
    # two computer-science papers match "Alcor" as a system name and "Trust the Expert"; they are listed but not downloaded
    skip = [p for p in sel if re.search(r"Load Balancing|Trust the Expert", p["title"])]
    sel = [p for p in sel if p not in skip]
    rows = []
    for p in sorted(sel, key=lambda p: p["id"]):
        d = D("data", "papers", "recent", p["id"]); os.makedirs(d, exist_ok=True); f = os.path.join(d, "paper.pdf")
        if not os.path.exists(f) or os.path.getsize(f) < 20000:
            subprocess.run(["curl", "-sS", "-L", "-m", "240", "-A", "Mozilla/5.0", "-o", f, f"https://export.arxiv.org/pdf/{p['id']}"], check=False); time.sleep(3)
        try:
            r = PdfReader(f); hits = []
            for k, pg in enumerate(r.pages):
                try: t = pg.extract_text() or ""
                except Exception: continue
                hits += [f"p{k + 1}: " + re.sub(r"\s+", " ", t[max(0, m.start() - 100):m.start() + 160]) for m in TARGET.finditer(t)]
            rows.append(dict(arxiv_id=p["id"], submitted=p["date"], title=p["title"], pages=len(r.pages), mentions=len(hits), context=" || ".join(hits[:5])))
        except Exception as e:
            rows.append(dict(arxiv_id=p["id"], submitted=p["date"], title=p["title"], pages=0, mentions=-1, context="unreadable: " + str(e)[:80]))
    os.makedirs(D("out", "novelty"), exist_ok=True)
    with open(D("out", "novelty", "recent_arxiv_fulltext_scan.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    summary = dict(since=SINCE, newest_submission=max(p["date"] for p in seen.values()), papers_matching_queries=len(seen), papers_scanned_in_full=len(rows),
                   papers_mentioning_alcor_mizar_or_identifiers=[r["arxiv_id"] for r in rows if r["mentions"] > 0], unreadable=[r["arxiv_id"] for r in rows if r["mentions"] < 0],
                   listed_but_not_scanned=[p["title"] for p in skip])
    json.dump(summary, open(D("out", "novelty", "recent_arxiv_fulltext_scan.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

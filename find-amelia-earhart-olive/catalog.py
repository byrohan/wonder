#!/usr/bin/env python3
"""Fetch and parse TIGHAR's Post-Loss Radio Signal Catalog (Brandenburg and Gillespie; five public HTML
pages on tighar.org) into out/catalog.csv: one row per entry with its time (GMT), frequency, the agency
or person, and TIGHAR's credibility judgement. Transmissions to Earhart carry credibility 'n/a'."""
import os, re, html, csv, time
from datetime import datetime
import requests

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
BASE = "https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Brandenburg/signalcatalog%s.html"
FIELDS = ["Identifier", "Z Time/Date", "Local Time/Date", "Gardner Time/Date", "Agency/Person", "Location", "Freq (kHz)", "Content", "Source", "Probability", "Qual Factors", "Credibility"]

def page(n):
    p = os.path.join(D, "cat%d.html" % n)
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True)
        r = requests.get(BASE % ("" if n == 1 else n), headers={"User-Agent": "research-script/1.0"}, timeout=60); r.raise_for_status()
        open(p, "wb").write(r.content); time.sleep(2)
    t = open(p, encoding="latin-1").read()
    t = re.sub(r"<script.*?</script>|<style.*?</style>", "", t, flags=re.S)
    t = re.sub(r"</td>", " | ", t); t = html.unescape(re.sub(r"<[^>]+>", " ", t)).replace("\xa0", " ")
    return re.sub(r"\s+", " ", t)

def main():
    os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True); rows = []
    for n in range(1, 6):
        t = page(n)
        for blk in re.split(r"\|\s*\d+\s+Identifier\s*\|", t)[1:]:
            parts = [x.strip() for x in blk.split("|")]; e = {"Identifier": parts[0]}; i = 1
            while i < len(parts) - 1:
                if parts[i] in FIELDS[1:] and parts[i] not in e: e[parts[i]] = parts[i + 1]; i += 2
                else: i += 1
                if "Credibility" in e: break
            m = re.match(r"(\d{4})Z?\s+(?:GMT\s+)?July\s+(\d+)", e.get("Z Time/Date", ""))
            if not m: m2 = re.match(r"(\d)(\d{4})", e["Identifier"]); m = m2 and re.match(r"(\d{4}) (\d)", "%s %s" % (m2.group(2), m2.group(1)))
            if not m: continue
            hh, mm, day = int(m.group(1)[:2]), int(m.group(1)[2:]), int(m.group(2))
            if hh > 23 or mm > 59: continue
            cred = e.get("Credibility", "").strip(". ").lower()
            cls = "tx" if cred in ("n/a", "") else "not" if cred.startswith("not") else "credible" if cred.startswith("credible") else "uncertain" if cred.startswith("uncertain") else "other"
            f = re.findall(r"\d{3,5}", e.get("Freq (kHz)", "").replace(",", ""))
            rows.append(dict(id=e["Identifier"], gmt=datetime(1937, 7, day, hh, mm).strftime("%Y-%m-%d %H:%M"), freq_khz=f[0] if f else "", who=e.get("Agency/Person", "")[:60],
                             where=e.get("Location", "")[:50], credibility=cls, credibility_text=e.get("Credibility", "")[:60], page=n))
    with open(os.path.join(O, "catalog.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    from collections import Counter
    print(len(rows), "entries;", dict(Counter(r["credibility"] for r in rows))); print("other:", [(r["id"], r["credibility_text"]) for r in rows if r["credibility"] == "other"][:10])
    print("by day:", dict(sorted(Counter(r["gmt"][8:10] for r in rows if r["credibility"] != "tx").items())))

if __name__ == "__main__":
    main()

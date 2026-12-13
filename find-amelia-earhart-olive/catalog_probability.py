#!/usr/bin/env python3
"""TIGHAR's catalog against its own propagation figures.

Each entry of the Post-Loss Radio Signal Catalog carries a "Reception Probability": "the probability that a
reported signal, if sent from NR16020 at Gardner, would be heard at the receiver site", computed by TIGHAR with
the ICEPAC ionospheric program. Each entry also carries a rating (credible, uncertain, not credible). This
script reads both and asks how they relate, and how many receptions the stated probabilities would lead one
to expect at each receiving site. Where an entry gives several figures (several frequencies, Morse and voice,
a range) the largest figure for a Gardner origin is used, the reading most favourable to the Gardner account.
Writes out/catalog_probability.json, out/catalog_probability.csv"""
import os, re, json, csv
import numpy as np
from scipy.stats import poisson
import catalog

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
SITES = [("Nauru, Samoa, two ships", r"Nauru|Tutuila|Samoa|Achilles|New Zealand Star"), ("San Francisco (Coast Guard)", r"COMFRANDIV"), ("Wake (Pan American)", r"Wake"), ("Midway (Pan American)", r"Midway"),
         ("Oahu (Mokapu, Honolulu, Wailupe)", r"Mokapu|Honolulu|Oahu|Wailupe|Hawaii"), ("Howland, Baker, Itasca", r"Howland|Baker|Itasca"), ("Home listeners (North America, Australia)", r".")]

def prob(text):
    segs = [x for x in re.split(r";", text) if "west coast" not in x] or [text]; t = " ".join(segs); t = re.sub(r"less than (?:one|1) chance in a \w+", "", t, flags=re.I); t = re.sub(r"[\d,]+\s*kHz", "", t)
    v = [float(x) for x in re.findall(r"(?<![\d.])(?:0?\.\d+|[01](?:\.0+)?)(?!\d)", t)]; v = [x for x in v if 0 <= x <= 1]
    if v: return max(v)
    if re.search(r"less than (?:one|1)", text, re.I): return 1e-12
    return None

def entries():
    rows = []
    for n in range(1, 6):
        t = catalog.page(n)
        for blk in re.split(r"\|\s*\d+\s+Identifier\s*\|", t)[1:]:
            parts = [x.strip() for x in blk.split("|")]; e = {"Identifier": parts[0]}; i = 1
            while i < len(parts) - 1:
                if parts[i] in catalog.FIELDS[1:] and parts[i] not in e: e[parts[i]] = parts[i + 1]; i += 2
                else: i += 1
                if "Credibility" in e: break
            cred = e.get("Credibility", "").strip(". ").lower(); cls = "tx" if cred in ("n/a", "") else "not credible" if cred.startswith("not") else "credible" if cred.startswith("credible") else "uncertain" if cred.startswith("uncertain") else "other"
            if cls in ("tx", "other"): continue
            who = e.get("Agency/Person", "") + " " + e.get("Location", ""); site = next(s for s, pat in SITES if re.search(pat, who))
            rows.append(dict(id=e["Identifier"], rating=cls, site=site, who=e.get("Agency/Person", "")[:50], freq=e.get("Freq (kHz)", "")[:30], probability_text=e.get("Probability", "")[:140], p=prob(e.get("Probability", ""))))
    return rows

def main():
    rows = entries(); out = dict(definition="probability that a reported signal, if sent from NR16020 at Gardner, would be heard at the receiver site (TIGHAR, ICEPAC)", by_rating={}, credible_by_site={})
    with open(os.path.join(O, "catalog_probability.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for cls in ("credible", "uncertain", "not credible"):
        v = np.array([r["p"] for r in rows if r["rating"] == cls and r["p"] is not None]); n = sum(r["rating"] == cls for r in rows)
        out["by_rating"][cls] = dict(entries=n, with_a_figure=len(v), median=round(float(np.median(v)), 4), below_0p01=int((v < 0.01).sum()), below_0p05=int((v < 0.05).sum()), at_least_0p5=int((v >= 0.5).sum()), at_least_0p85=int((v >= 0.85).sum())); print(cls, out["by_rating"][cls])
    K = 200                                    # a generous number of separate transmissions from the aircraft, each a chance to be heard at every site
    for site, _ in SITES:
        v = np.array([r["p"] for r in rows if r["rating"] == "credible" and r["site"] == site and r["p"] is not None])
        if not len(v): continue
        exp = K * float(v.max()); e = dict(credible_receptions=len(v), figures=sorted(round(float(x), 9) for x in v), largest=float(v.max()), median=float(np.median(v)), expected_receptions_if_200_transmissions_at_the_largest_figure=round(exp, 2), chance_of_at_least_this_many=float(f"{poisson.sf(len(v) - 1, exp):.2e}"))
        out["credible_by_site"][site] = e; print(f"{site:36s} n {len(v):2d} largest {v.max():.4g} median {np.median(v):.3g} expected at K=200 {exp:7.2f}  P(>=n) {e['chance_of_at_least_this_many']:.1e}")
    low = [r for r in rows if r["rating"] == "credible" and r["p"] is not None and r["p"] < 0.01]; out["credible_below_0p01"] = [dict(id=r["id"], who=r["who"], p=r["p"]) for r in low]
    out["transmissions_assumed"] = K; json.dump(out, open(os.path.join(O, "catalog_probability.json"), "w"), indent=1)

if __name__ == "__main__":
    main()

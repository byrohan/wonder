"""Has anyone catalogued the Alcor companion before?  Re-runnable literature/catalogue checks.

1. VizieR all-catalogue cone search (CfA mirror; CDS Strasbourg was offline in Dec 2026).
2. SIMBAD cone search (Harvard mirror).
3. Washington Double Star Catalog: every component listed for the Mizar-Alcor system.
4. UltracoolSheet: nearest entry.
5. arXiv API: papers mentioning Alcor together with companion / brown dwarf.
6. SIMPLE database of substellar objects (SQLite file from its GitHub repository): nearest entry and name search.
7. Multiple Star Catalog (Tokovinin), release of 19 June 2026: every component and subsystem of WDS 13239+5456.
Writes out/alcor_c_novelty_checks.json.
"""
import os, re, io, json, sys, datetime
import numpy as np, pandas as pd, requests

HERE = os.path.dirname(__file__); sys.path.insert(0, HERE)
D = lambda *p: os.path.join(HERE, "..", *p)
RA2000, DEC2000 = 201.306951, 54.997003          # Gaia DR4 position propagated to J2000.0
H = {"User-Agent": "Mozilla/5.0"}
# raw survey detection lists: being in these says the source was imaged, not that it was recognised
SURVEY_LISTS = ("I/355", "I/350", "I/345", "I/337", "II/328", "II/311", "II/363", "II/365", "II/349", "II/381", "II/389", "IV/38", "IV/39",
                "V/147", "V/154", "V/139", "II/294", "VII/292", "VI/42", "II/246")


def vizier(radius=6):
    # the all-catalogue query takes ~2 minutes and the mirror often cuts python-requests off mid-stream; curl copes
    import subprocess, time
    url = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-c={RA2000}%2B{DEC2000}&-c.rs={radius}&-out.max=3&-out.add=_r&-out.meta="
    text = ""
    for attempt in range(2):
        text = subprocess.run(["curl", "-sS", "-m", "400", "-A", "Mozilla/5.0", url], capture_output=True).stdout.decode("utf-8", "ignore")
        if text.count("#RESOURCE=") > 50: break
        time.sleep(20)
    source = "live query"
    if text.count("#RESOURCE=") <= 50:      # mirror cut the response short: use the complete response saved on 2026-12-10
        text = open(D("out", "novelty", "vizier_allcat_6arcsec_2026-12-10.tsv"), errors="ignore").read()
        source = "saved response of 2026-12-10 (same query, centre 201.30695 +54.99700); live query was truncated by the mirror"
    hits, n_cat = [], 0
    for b in re.split(r"\n#RESOURCE=", text)[1:]:
        n_cat += 1
        name = re.search(r"#Name: (.*)", b); title = re.search(r"#Title: (.*)", b)
        for tb in re.split(r"\n#Table\s+", b)[1:]:
            lines = tb.split("\n"); idx = [i for i, l in enumerate(lines) if l and set(l) <= set("-\t ")]
            rows = [l for l in lines[idx[0] + 1:] if l.strip() and not l.startswith("#")] if idx else []
            if rows:
                cat = name.group(1) if name else "?"
                hits.append(dict(catalogue=cat, title=(title.group(1) if title else "")[:90], n_rows=len(rows),
                                 min_sep_arcsec=min(float(x.split("\t")[0]) for x in rows), survey_source_list=cat in SURVEY_LISTS))
    return dict(radius_arcsec=radius, source=source, n_catalogues_returned=n_cat, tables_with_a_row=hits,
                non_survey_hits=[h for h in hits if not h["survey_source_list"]])


def simbad(radius_arcsec):
    q = (f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{RA2000},{DEC2000}))*3600 AS sep FROM basic "
         f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA2000},{DEC2000},{radius_arcsec / 3600.0}))=1 ORDER BY sep")
    r = requests.post("https://simbad.harvard.edu/simbad/sim-tap/sync", data={"request": "doQuery", "lang": "adql", "format": "csv", "query": q}, headers=H, timeout=120)
    return pd.read_csv(io.StringIO(r.text)).to_dict("records")


def wds():
    path = D("data", "ref", "wds", "wdsweb_summ2.txt")
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        open(path, "wb").write(requests.get("https://www.astro.gsu.edu/wds/Webtextfiles/wdsweb_summ2.txt", headers=H, timeout=600).content)
    rows = [l.rstrip() for l in open(path, errors="ignore") if l.startswith("13239+5456") or l.startswith("13254+5459")]
    ent = [dict(disc=l[10:17].strip(), comp=l[17:22].strip(), last_obs=l[28:32].strip(), rho_last_arcsec=l[52:57].strip(), mags=l[58:69].strip()) for l in rows]
    # Alcor is component C of WDS 13239+5456; a 33" companion would appear as a C-something pair with rho near 33
    near = [e for e in ent if e["comp"].startswith("C") and e["rho_last_arcsec"].replace(".", "").isdigit() and 25 < float(e["rho_last_arcsec"]) < 45]
    return dict(n_entries=len(ent), entries=ent, alcor_pairs_between_25_and_45_arcsec=near)


def ucs():
    s = pd.read_csv(D("data", "ref", "ucs", "ucs_Main.csv"), low_memory=False)
    ra, dec = pd.to_numeric(s.ra_j2000_formula, errors="coerce"), pd.to_numeric(s.dec_j2000_formula, errors="coerce")
    sep = np.hypot((ra - RA2000) * np.cos(np.deg2rad(DEC2000)), dec - DEC2000) * 60
    i = sep.idxmin()
    return dict(n_rows=len(s), nearest_entry=str(s.name[i]), nearest_sep_arcmin=float(sep[i]))


def simple_db():
    """SIMPLE archive of brown dwarfs and low-mass stars (simple-bd-archive.org), queried from its published SQLite file."""
    import sqlite3, math
    path = D("data", "ref", "simple", "SIMPLE.sqlite")
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        open(path, "wb").write(requests.get("https://raw.githubusercontent.com/SIMPLE-AstroDB/SIMPLE-binary/main/SIMPLE.sqlite", headers=H, timeout=600).content)
    cur = sqlite3.connect(f"file:{path}?mode=ro", uri=True).cursor()
    rows = cur.execute("SELECT source, ra, dec FROM Sources WHERE ra IS NOT NULL AND dec IS NOT NULL").fetchall()
    sep, name = min((math.hypot((r[1] - RA2000) * math.cos(math.radians(DEC2000)), r[2] - DEC2000) * 60, r[0]) for r in rows)
    named = cur.execute("SELECT other_name FROM Names WHERE other_name LIKE '%Alcor%' OR other_name LIKE '%Mizar%' OR other_name LIKE '%80 UMa%' "
                        "OR other_name LIKE '%1565090038328509696%'").fetchall()
    return dict(n_sources=len(rows), nearest_entry=name, nearest_sep_arcmin=float(sep), names_matching_alcor_mizar_or_source_id=[n[0] for n in named])


def msc():
    """Tokovinin's Multiple Star Catalog, latest tarball: subsystems and components recorded for the Mizar-Alcor system."""
    import tarfile
    d = D("data", "ref", "msc"); tgz = os.path.join(d, "newmsc-20260619.tar.gz")
    if not os.path.exists(tgz):
        os.makedirs(d, exist_ok=True)
        open(tgz, "wb").write(requests.get("http://www.ctio.noirlab.edu/~atokovin/stars/newmsc-20260619.tar.gz", headers=H, timeout=600).content)
    out = {}
    with tarfile.open(tgz) as t:
        for name in ("sys.tsv", "comp.tsv", "notes.tsv"):
            lines = t.extractfile(name).read().decode("latin-1").splitlines()
            out[name] = [re.sub(r"\s+", " ", ln).strip() for ln in lines if ln.startswith("13239+5456")]
    seps = [float(ln.split("|")[7]) for ln in out["sys.tsv"] if ln.split("|")[8].strip() == '"']
    return dict(release="2026-06-19", n_subsystems=len(out["sys.tsv"]), subsystems=out["sys.tsv"], components=out["comp.tsv"], notes=out["notes.tsv"],
                subsystem_separations_arcsec=seps, any_subsystem_between_25_and_45_arcsec=bool([x for x in seps if 25 < x < 45]))


def arxiv():
    out = {}
    for q in ('all:Alcor AND all:"brown dwarf"', 'all:Alcor AND all:companion', 'all:"80 UMa"', 'all:Mizar AND all:Alcor'):
        r = requests.get("https://export.arxiv.org/api/query", params={"search_query": q, "sortBy": "submittedDate", "sortOrder": "descending", "max_results": 10}, headers=H, timeout=120)
        out[q] = [(e[0][:10], re.sub(r"\s+", " ", e[1])[:110]) for e in re.findall(r"<entry>.*?<published>(.*?)</published>.*?<title>(.*?)</title>", r.text, flags=re.S)]
    return out


if __name__ == "__main__":
    res = dict(checked_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), position_j2000=(RA2000, DEC2000))
    for name, f in (("vizier_all_catalogues", vizier), ("simbad_20arcsec", lambda: simbad(20)), ("simbad_60arcsec", lambda: simbad(60)),
                    ("wds", wds), ("ultracoolsheet", ucs), ("simple_database", simple_db), ("multiple_star_catalog", msc), ("arxiv", arxiv)):
        try: res[name] = f()
        except Exception as e: res[name] = dict(error=repr(e)[:200])
    json.dump(res, open(D("out", "alcor_c_novelty_checks.json"), "w"), indent=1, default=str)
    v = res["vizier_all_catalogues"]
    print("VizieR:", v.get("n_catalogues_returned"), "catalogues answered;", len(v.get("tables_with_a_row", [])), "tables have a row;", "non-survey hits:", v.get("non_survey_hits"))
    print("SIMBAD 20\":", res["simbad_20arcsec"]); print("SIMBAD 60\":", res["simbad_60arcsec"])
    print("WDS:", res["wds"].get("n_entries"), "entries; Alcor pairs at 25-45\":", res["wds"].get("alcor_pairs_between_25_and_45_arcsec"))
    print("UCS:", res["ultracoolsheet"]); print("SIMPLE:", res["simple_database"])
    print("MSC:", {k: res["multiple_star_catalog"].get(k) for k in ("n_subsystems", "subsystem_separations_arcsec", "any_subsystem_between_25_and_45_arcsec")}); print("arXiv:", json.dumps(res["arxiv"])[:900])

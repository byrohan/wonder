#!/usr/bin/env python3
"""Download the ICOADS Release 3.1 'final untrimmed' IMMA1 files for June and July 1937
from NOAA NCEI (public, no login) and extract every marine report in the equatorial
Pacific box 20S-20N, 135E-160W for 28 Jun - 8 Jul 1937.

Output: data/IMMA1_R3.1.0_1937-0[67].gz (raw, kept out of git) and
        out/icoads_1937_box.csv (small, committed).

Source: https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/
Format: IMMA1 (https://icoads.noaa.gov/e-doc/imma/R3.0-imma1.pdf) - fixed-width 108-char core
        followed by attachments; attachment 1 carries deck (DCK), source (SID), platform (PT).
"""
import os, gzip, csv, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data"); OUT = os.path.join(HERE, "out")
os.makedirs(DATA, exist_ok=True); os.makedirs(OUT, exist_ok=True)
BASE = "https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim"
FILES = ["IMMA1_R3.1.0_1937-06.gz", "IMMA1_R3.1.0_1937-07.gz"]
BOX = dict(lat0=-20, lat1=20, lon0=135, lon1=200)   # lon in 0-360
DAY0, DAY1 = (6, 28), (7, 8)

# (name, start, end) 1-indexed inclusive, IMMA1 core
CORE = [("YR",1,4),("MO",5,6),("DY",7,8),("HR",9,12),("LAT",13,17),("LON",18,23),("IM",24,25),
        ("ATTC",26,26),("TI",27,27),("LI",28,28),("DS",29,29),("VS",30,30),("NID",31,32),("II",33,34),
        ("ID",35,43),("C1",44,45),("DI",46,46),("D",47,49),("WI",50,50),("W",51,53),("VI",54,54),
        ("VV",55,56),("WW",57,58),("W1",59,59),("SLP",60,64),("A",65,65),("PPP",66,68),("IT",69,69),
        ("AT",70,73),("WBTI",74,74),("WBT",75,78),("DPTI",79,79),("DPT",80,83),("SI",84,85),
        ("SST",86,89),("N",90,90),("NH",91,91),("CL",92,92),("HI",93,93),("H",94,94),("CM",95,95),
        ("CH",96,96),("WD",97,98),("WP",99,100),("WH",101,102),("SD",103,104),("SP",105,106),("SH",107,108)]
SCALE = {"HR":0.01,"LAT":0.01,"LON":0.01,"W":0.1,"SLP":0.1,"AT":0.1,"WBT":0.1,"DPT":0.1,"SST":0.1}

def num(s, scale=None):
    s = s.strip()
    if not s: return None
    try: v = int(s)
    except ValueError: return None
    return round(v*scale, 2) if scale else v

def parse(line):
    rec = {}
    for name, a, b in CORE:
        raw = line[a-1:b]
        rec[name] = raw.strip() if name in ("ID","C1","ATTC","VS","N","NH","CL","H","CM","CH") else num(raw, SCALE.get(name))
    # walk attachments
    pos = 108; rec["DCK"] = rec["SID"] = rec["PT"] = None; rec["SUPP"] = ""
    while pos + 4 <= len(line):
        atti = line[pos:pos+2].strip(); attl = line[pos+2:pos+4].strip()
        if not atti: break
        try: ai = int(atti)
        except ValueError: break
        if ai == 99:           # supplemental: rest of line is the original record
            rec["SUPP"] = line[pos+4:].rstrip("\n"); break
        try: al = int(attl)
        except ValueError: break
        body = line[pos:pos+al]
        if ai == 1:            # ATTI ATTL BSI(1) B10(3) B1(2) DCK(3) SID(3) PT(2)
            rec["DCK"] = num(body[10:13]); rec["SID"] = num(body[13:16]); rec["PT"] = num(body[16:18])
        if al <= 0: break
        pos += al
    return rec

def download(fn):
    path = os.path.join(DATA, fn)
    if os.path.exists(path) and os.path.getsize(path) > 100000: return path
    for attempt in range(4):
        try:
            with requests.get(f"{BASE}/{fn}", stream=True, timeout=300) as r:
                r.raise_for_status()
                with open(path + ".part", "wb") as f:
                    for chunk in r.iter_content(1 << 20): f.write(chunk)
            os.replace(path + ".part", path); return path
        except Exception as e:
            print("retry", fn, repr(e)[:200]); time.sleep(5*(attempt+1))
    sys.exit("download failed: " + fn)

def main():
    rows = []; total = 0
    for fn in FILES:
        p = download(fn); print("have", fn, os.path.getsize(p), "bytes")
        with gzip.open(p, "rt", encoding="latin-1") as f:
            for line in f:
                total += 1
                try:
                    lat = int(line[12:17])/100.0; lon = int(line[17:23])/100.0
                    mo = int(line[4:6]); dy = int(line[6:8])
                except ValueError:
                    continue
                if lon < 0: lon += 360
                if not (BOX["lat0"] <= lat <= BOX["lat1"] and BOX["lon0"] <= lon <= BOX["lon1"]): continue
                if (mo, dy) < DAY0 or (mo, dy) > DAY1: continue
                rec = parse(line); rec["LON360"] = lon; rows.append(rec)
    cols = ["YR","MO","DY","HR","LAT","LON360","ID","C1","DCK","SID","PT","DI","D","WI","W","SLP","AT","SST",
            "N","NH","CL","CM","CH","VV","WW","W1","DS","VS","II","IM","LI","TI","SUPP"]
    rows.sort(key=lambda r: (r["MO"], r["DY"], r["HR"] if r["HR"] is not None else -1, r["LON360"]))
    out = os.path.join(OUT, "icoads_1937_box.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    print(f"scanned {total} reports; kept {len(rows)} in box -> {out}")

if __name__ == "__main__":
    main()

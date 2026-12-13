"""Check IMMA reports against a separate reconstruction of the carrier track."""
from pathlib import Path
import os
from collections import namedtuple
import subprocess
from hashlib import sha256
import math
import gzip
import re

import numpy as np
import pymupdf

ROOT = Path(os.environ.get("OCEAN_ROOT","sources"))
NOAA = "https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/"
NAV = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/"
FILES = {
    "06": ("ocean06.gz", NOAA+"IMMA1_R3.1.0_1937-06.gz",
           "5ed7da04fc15282157ef2d5e8aa4aa21cc08c05d36e1016f523b453afa0ae2ce"),
    "07": ("ocean07.gz", NOAA+"IMMA1_R3.1.0_1937-07.gz",
           "04c6a8dfc80f8cc43672117527e6d6d30513110c29658aa5f5e2a0f187e584da"),
    "LEX": ("LEX.pdf", NAV+"LEX.PDF",
            "8e59319f3da0fc4490a1d8edf59c4a3fd868c29031f7ffb977aeafe1e2f385c8"),
}
Record = namedtuple("Record","day hour lat lon deck ship uid raw")
HOWLAND = (48/60,360-176-37/60)
GARDNER = (-4-40/60,360-174-32/60)
CONTACT = (4+38/60,177+32/60)


def get(k):
    name,url,digest = FILES[k]
    ROOT.mkdir(exist_ok=True,parents=True)
    path = ROOT/name
    if not path.is_file():
        part = path.with_suffix(".part")
        subprocess.run(["curl","--proto","=https","--proto-redir","=https",
                        "-fsSL","--retry","2","--max-time","120","-o",str(part),url],check=True)
        if sha256(part.read_bytes()).hexdigest()!=digest:
            raise ValueError("download does not match "+url)
        part.replace(path)
    assert sha256(path.read_bytes()).hexdigest()==digest
    return path


def distance(a,b):
    """Arc length with one arc minute = one nautical mile."""
    u,v = map(math.radians,a)
    w,x = map(math.radians,b)
    h = math.sin((u-w)/2)**2+math.cos(u)*math.cos(w)*math.sin((v-x)/2)**2
    return 2*60*math.degrees(math.asin(min(1,math.sqrt(h))))


def reports(m="07"):
    with gzip.open(get(m),"rt",encoding="latin1") as f:
        for s in f:
            if not s.startswith("1937") or not s[6:8].strip() or not s[12:17].strip() or not s[17:23].strip():
                continue
            assert s[108:112]==" 165", repr(s[108:112])
            uid = re.search(r"9815([0-9A-Z]{6})",s[165:])
            yield Record(int(s[6:8]),int(s[8:12])/100 if s[8:12].strip() else None,
                         int(s[12:17])/100,int(s[17:23])/100%360,s[118:121],
                         s[34:43].strip(),uid[1] if uid else "?",s)


def navigation(key="LEX"):
    def dm(s):
        n,m = s[:-6],s[-6:]
        return (-1 if "-" in s else 1)*(abs(int(n))+abs(float(m))/60)
    out = {}
    with pymupdf.open(get(key)) as doc:
        for page in doc:
            for s in page.get_text().splitlines():
                if not re.match(r"^ \d\d 07 1937 [ *]\d{4}",s) or not s[17:27].strip():
                    continue
                hour=int(s[1:3])*24+int(s[13:15])+int(s[15:17])/60
                pos=(dm(s[17:27]),dm(s[27:37])%360)
                out[hour] = (*pos,s[12]=="*",s.split()[-1])
    return out


def match(legs,t):
    keys=sorted(legs)
    if t<keys[0] or t>keys[-1]:
        return None
    return tuple(np.interp(t,keys,[legs[u][i] for u in keys]) for i in range(2))


def offset_test(jul):
    legs=navigation()
    rows=[r for r in jul if r.deck=="281" and 12<=r.day<=20 and
          -5<=r.lat<=12 and 172<=r.lon<=192 and r.hour is not None]
    print("Deck 281 vs Jacobson, NM to ship at archive UTC - 30 min, with calendar offsets")
    print("UID      day hr    lat    lon     -24       0     +24      preferred ship row")
    sample=[]
    for r in rows:
        t=r.day*24+r.hour-.5
        d=[distance(r[2:4],match(legs,t+h)) if match(legs,t+h) else np.nan for h in (-24,0,24)]
        shift=24 if r.lon<180 else 0
        p=legs.get(t+shift)
        print(r.uid, f"{r.day:5} {r.hour:2.0f}  {r.lat:5.1f} {r.lon:6.1f}",
              *(f"{x:7.1f}" for x in d),
              f"   {p[0]:5.2f} {p[1]:6.2f}  #{p[3]}{'*' if p[2] else ''}" if p else "")
        sample.append((r,t,shift,p))
    for group in (True,False):
        print("longitude", "<180" if group else ">=180")
        for delta in [-.5,0,.5]:
            v=[]
            for r,t,shift,p in sample:
                if (r.lon<180)!=group:
                    continue
                ps=[match(legs,t+.5+delta+h) for h in (-24,0,24)]
                if all(ps):
                    v.append([distance(r[2:4],x) for x in ps])
            d=np.array(v)
            print("hour adjustment",delta,"n",len(d),"medians",np.round(np.median(d,axis=0),2),
                  "argmin counts",np.bincount(d.argmin(axis=1),minlength=3))
        v=[]
        for r,t,shift,p in sample:
            if (r.lon<180)==group and p and p[2] and match(legs,t):
                v.append([distance(r[2:4],match(legs,t)), distance(r[2:4],p[:2])])
        print("starred rows",len(v),"median unadjusted / date-rule",np.median(v,axis=0).round(2))
    # Check a candidate explanation for the half-degree centres. This is
    # fitted to the records here, not a general rule for decoding deck 281.
    west=[(r,t) for r,t,shift,p in sample if shift==24]
    for h in (-48,-24,0,24,48):
        pairs=[(r,match(legs,t+h)) for r,t in west if match(legs,t+h)]
        rounded=[r.uid for r,p in pairs if tuple(np.round(p)+.5)==r[2:4]]
        floor=[r.uid for r,p in pairs if tuple(np.floor(p)+.5)==r[2:4]]
        print("Day lag",h/24,"available",len(pairs),"floor+.5",len(floor),
              "round+.5",len(rounded),rounded)
    print("At -0.5 h then +24 h, subtract 0.5 deg on both axes, NM")
    print([(r.uid,round(distance((r.lat-.5,r.lon-.5),match(legs,t+24)),1)) for r,t in west])
    return sample


def proximity(jul):
    for name,loc,ds in [("Howland",HOWLAND,(2,9)),("Gardner",GARDNER,(2,9)),
                        ("Gardner",GARDNER,(1,31)),("Howland 281",HOWLAND,(1,31))]:
        rows=[r for r in jul if ds[0]<=r.day<=ds[1] and ("281" not in name or r.deck=="281")]
        d,r=min(((distance(loc,r[2:4]),r) for r in rows),key=lambda x:x[0])
        print(name,ds,"nearest",round(d,2),"NM",r[:-1])
    for include in (True,False):
        rows=[r for r in jul if (include or r.deck!="281") and 15<=r.day<=17]
        d,r=min(((distance(CONTACT,r[2:4]),r) for r in rows),key=lambda x:x[0])
        print("July 15-17, include 281",include,round(d,2),"NM",r[:-1])
        # Window 0700-1042 ship time July 16. Maximal time available for travel.
        near=[]
        for r in rows:
            if r.hour is None:
                hours=[0,24]
            else:
                hours=[r.hour]
            dt=max(abs((r.day-16)*24+h-u) for h in hours for u in (18.5,22.2))
            d=distance(CONTACT,r[2:4])
            near.append((max(0,d-50)/dt,d,r[:-1]))
        print("Lowest possible speed allowing 50 NM total uncertainty, kt")
        for sp,d,info in sorted(near,key=lambda t:t[0])[:4]:
            print(round(sp,3),round(d,1),info)


def voyage(jul):
    # Independent checks on Cobalt R15. Keep the same approximate island proxies here.
    how=(.8067,183.3833)
    gar=(-4.675,185.483)
    nm_scale=3440.065*math.pi/10800
    ships=[(24*(r.day+offset)+r.hour,r) for rows,offset in [(reports("06"),0),(jul,30)]
           for r in rows if r.ship in ("379140","379141")]
    ships.sort()
    def supplement(r):
        m=re.search(r"37914[01]237914[ A]37(\d{4})[A-Z]{3}(\d{2})(\d{2})(\d{2})S(\d{3})(\d{2})E",r.raw)
        day,h,deg,minute,lon,lm=map(int,m.groups())
        assert day%100==r.day and h==r.hour
        return (-deg-minute/60,lon+lm/60)
    print("379140/1 reports",len(ships))
    for t,r in ships:
        p=supplement(r)
        if t in (ships[0][0],ships[-1][0]) or 31*24+18<=t<=34*24:
            print(t,r.uid,r[2:4],p)
    print("First from Auckland NM",distance((-36.84,174.77),ships[0][1][2:4])*nm_scale)
    for pos in (lambda r:r[2:4],supplement):
        speeds=[distance(pos(x),pos(y))*nm_scale/(b-a) for (a,x),(b,y) in zip(ships,ships[1:]) if 0<b-a<=18]
        print("median speed, kt",round(np.median(speeds),3))
    cases=[r for r in jul if r.ship=="JP015956" and r.day in (7,8,9)]
    print("July 7/8/9 same-ID sandwich")
    for r in cases:
        print(r[:-1],"SST 0.1 deg C",r.raw[85:89],"end",r.raw[-12:].strip())
    for a,b in zip(cases,cases[1:]):
        print("kt between adjacent days",round(distance(a[2:4],b[2:4])/24,1))
    for loc in (how,gar):
        by_dist=sorted([(distance(loc,r[2:4])*nm_scale,r) for r in jul
                    if 2<=r.day<=9 and r.uid!="0K8RIA"],key=lambda pair:pair[0])
        print("Excluding 0K8RIA, two closest",[(round(d,2),r[:-1]) for d,r in by_dist[:2]])
    print("R15 box 281 count",sum(r.deck=="281" and -14<=r.lat<=16 and 158<=r.lon<=200 for r in jul))


if __name__=="__main__":
    jul=list(reports())
    voyage(jul)
    offset_test(jul)
    proximity(jul)

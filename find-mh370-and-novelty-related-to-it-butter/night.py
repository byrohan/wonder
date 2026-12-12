"""One daily public VIIRS display tile covering the R27 site. Day is the tile label."""
from datetime import date,timedelta
from pathlib import Path
from hashlib import sha256
import requests,numpy as np,time,io
from PIL import Image
from evidence import export
ROOT=Path('cache/night')
ROOT.mkdir(exist_ok=True,parents=True)
BASE='https://gibs.earthdata.nasa.gov/wmts/epsg4326/best/VIIRS_SNPP_DayNightBand/default/'
SIDE=512
STEP=4.5/SIDE
def dates():
    # Get the public-contact control days first, then a matched off-season sample,
    # then full deep-tow days. Never fetch any tile twice.
    from contacts import contacts
    import re
    def gen():
        for r in contacts():
            x,y=r['lonlat']
            if not (85.5<=x<90 and -40.5<=y<-36):continue
            m=re.search(r'_(201[4-6]\d{4})_\d{6}_',r['ACOUSTIC_S'])
            if not m:continue
            t=date.fromisoformat(m[1])
            for i in [0,-1,1]:yield t+timedelta(days=i)
        for i in range(0,365,4):yield date(2013,1,1)+timedelta(days=i)
        t=date(2014,10,5)
        while t<=date(2016,10,22):
            yield t
            t+=timedelta(days=1)
    return list(dict.fromkeys(gen()))
def fetch():
    client=requests.Session()
    client.headers.update({'User-Agent':'MH370-research/1.0 (public data comparison)'})
    rows=[]
    for j,d in enumerate(dates()):
        p=ROOT/f'{d}.png'
        if not p.exists():
            time.sleep(2.1)
            try:
                r=client.get(BASE+str(d)+'/1km/6/28/59.png',timeout=(15,40))
                if r.status_code==429:print('rate limited, stopping');break
                r.raise_for_status()
                with Image.open(io.BytesIO(r.content)) as a:
                    assert a.size==(512,512) and a.format=='PNG'
                    a.verify()
                p.write_bytes(r.content)
            except (requests.RequestException,OSError) as e:
                print('absent',d,type(e).__name__,flush=True)
                time.sleep(9)
                continue
        rows.append(dict(day=d,sha256=sha256(p.read_bytes()).hexdigest()))
        if j%10==0: print(j,d,len(rows),flush=True)
    export('night_inputs',rows)
if __name__=='__main__':fetch()

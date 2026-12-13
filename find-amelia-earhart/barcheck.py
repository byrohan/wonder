"""Independent cross-check of Butter R76, using the 1937 NOAA IMMA archive."""
import numpy as np, gzip,collections,statistics,math,time
from ocean_logs import FILES,NOAA,get,ROOT
import hashlib
from pathlib import Path

def pressure(z):
    return z+10000 if z<500 else z
groups=collections.defaultdict(list)
files=[]
for line in Path('cards.sha256').read_text().splitlines():
    sha,name=line.split()
    m=name[5:7]
    FILES[m]=(name,NOAA+'IMMA1_R3.1.0_1937-'+m+'.gz',sha)
    downloading=not (ROOT/name).exists()
    files.append(get(m))
    if downloading: time.sleep(1.1)
for f in files:
    with gzip.open(f,'rb') as stream:
        for row in stream:
            if row[118:124]!=b'216 93':continue
            k=row[205:]
            try:
                h=pressure(int(k[42:46])); corrected=pressure(int(k[49:53]))
                temp=int(k[46:49]); ang=int(k[18:20])+int(k[20:22])/60.
            except ValueError:continue
            if min(h,corrected)<9500 or max(h,corrected)>10500 or abs(h-corrected)>=200 or not (250<temp<325 and ang<=90):continue
            adjust=1.-.00264*math.cos(2*math.radians(ang))-.000163*(temp-273.15)
            groups[k[1:7].decode()].append((corrected-h*adjust)*.1)
m={k:statistics.median(v) for k,v in groups.items() if len(v)>=10}
keys={k[:5]:np.array([v,m[k[:5]+'A']]) for k,v in m.items() if k.endswith(' ') and k[:5]+'A' in m}
d={k:max(abs(keys['37914']-v)) for k,v in keys.items()}
print(len(keys),keys['37914'])
for r in (.05,.10,.15,.2):
 print(r,sorted([k for k in keys if d[k]<=r]))

"""Investigate hard seabed classifications for promising returns off Kerry.

Use five 40 km squares and publish only counts and anonymous measurements.
Use the map's own legend, ignore blended pixels and retain missing coverage.
"""
from hashlib import sha256
import json
import time

import cv2
import numpy as np
import pandas as pd
import requests

from fetch import CACHE
from inventories import gsi,ukho,xy
from navigation import association
from echoes import extract_bs

SERVICE='https://infomar.marine.ie/arcgis/rest/services/INFOMAR/SeabedClassification/MapServer'
KEY='CE04_05'
SAMPLE=[1,2,3,8,10,14,15,29]


def frame():
    t=pd.read_csv(CACHE/(KEY+'.csv'))
    return t.sort_values('score',ascending=False,kind='stable').reset_index(drop=True)


def focal(t):
    return t.iloc[np.array(SAMPLE)-1]


def centres(g,t):
    kerr=(np.round(xy(focal(t)).mean(axis=0)/10000)*10000).astype(int)
    z=association('VEDAMORE',g,ukho())[0]
    ved=(np.round(np.array([z.x,z.y])/10000)*10000).astype(int)
    options=np.unique(np.round(xy(g)/10000)*10000,axis=0)
    result=[kerr,ved]
    for k in range(3):
        a=options[(abs(options[:,None,:]-np.stack(result)).max(axis=2)>=40000).all(axis=1)]
        d=abs(a[:,None,:]-xy(g)).max(axis=2)
        m=a[np.argmax((d<19850).sum(axis=1))]
        result.append(m.astype(int))
    return result


def filename(index):
    return CACHE/('shelfsubstrate'+(str(index) if index else '')+'.png')


def download(index,centre):
    x,y=centre
    r=20000
    bounds=','.join(map(str,(x-r,y-r,x+r,y+r)))
    params=dict(bbox=bounds,bboxSR=32629,imageSR=32629,size='4000,4000',layers='show:0',
                format='png32',f='image',transparent='true')
    fn=filename(index)
    if not fn.exists():
        a=requests.get(SERVICE+'/export',params=params,timeout=180)
        a.raise_for_status()
        if a.content[:4]!=b'\x89PNG':
            raise ValueError('Expected a PNG')
        fn.write_bytes(a.content)
    print('area',index,'SHA256',sha256(fn.read_bytes()).hexdigest(),flush=True)
    return fn


def legend():
    p=CACHE/'shelfsubstyle.json'
    if not p.exists():
        a=requests.get(SERVICE+'/0',params={'f':'json'},timeout=40)
        a.raise_for_status()
        p.write_bytes(a.content)
    style=json.loads(p.read_bytes())['drawingInfo']['renderer']['uniqueValueInfos']
    return {tuple(c['symbol']['color']):c['value'] for c in style}


def classes(fn,lookup,centre,points):
    img=cv2.imread(str(fn),cv2.IMREAD_UNCHANGED)
    assert img.shape==(4000,4000,4)
    rgba=img[:,:,[2,1,0,3]]
    rock=next(k for k,v in lookup.items() if v=='Rock')
    rows=[]
    for q in points.itertuples():
        j=round((q.x-centre[0]+20000)/10-.5)
        i=round((centre[1]+20000-q.y)/10-.5)
        if min(i,j,3999-i,3999-j)<13:
            continue
        value=lookup.get(tuple(rgba[i,j]),'unresolved')
        a=rgba[i-13:i+14,j-13:j+14]
        frac=(a==rock).all(axis=2).mean()
        rows.append(dict(idx=q.Index,category=value,rock_fraction=frac))
    return pd.DataFrame(rows,columns=['idx','category','rock_fraction'])


def acoustics(t):
    core=focal(t)
    a=extract_bs(KEY,core)
    radius=np.hypot(*np.ogrid[-90:91,-90:91])*2.5
    for p in core.itertuples():
        z=a[str(p.Index)]
        contrast=np.nanpercentile(z[radius<25],98)-np.nanpercentile(z[(radius>100)&(radius<160)],98)
        d=np.hypot(t.x-p.x,t.y-p.y)
        ang=abs((t.angle-p.angle+90)%180-90)
        ok=(t.grid==p.grid)&t.depth.between(60,90)&(t.length>20)&(t.aspect>=1.8)&(t.hi>=1.2)
        near=ok&(d>10)&(d<=2000)
        print('dimensions, relief, acoustic contrast, aligned/nearby',
              np.round([p.length,p.beam,p.hi,contrast],2),int((near&(ang<=15)).sum()),int(near.sum()))


def main():
    g=gsi()
    t=frame()
    lookup=legend()
    last=None
    parts=[]
    for index,centre in enumerate(centres(g,t)):
        if not filename(index).exists():
            if last is not None:
                time.sleep(max(0.,80-(time.monotonic()-last)))
            last=time.monotonic()
        fn=download(index,centre)
        if index==0:
            cases=classes(fn,lookup,centre,focal(t))
            print(cases.drop(columns='idx').round(4).to_string(index=False))
        result=classes(fn,lookup,centre,g)
        parts.append(result)
        print('GSI centres',len(result),'rock',int(result.category.eq('Rock').sum()),flush=True)
    q=pd.concat(parts,ignore_index=True)
    assert not q.idx.duplicated().any()
    print('all GSI',len(q),q.category.value_counts().to_dict())
    rock=q[q.category.eq('Rock')]
    print('rock at centre with <5% rock in 270 m square',int((rock.rock_fraction<.05).sum()))
    ship=g.loc[q.idx,'vesselname'].notna().values
    print('named GSI',int(ship.sum()),q.loc[ship,'category'].value_counts().to_dict())
    acoustics(t)


if __name__=='__main__':
    main()

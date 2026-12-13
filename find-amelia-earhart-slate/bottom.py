"""Assess available data at selected chart squares, separately by source.

Source-ID cells record a compilation, areas printed in gray are simplified,
and sharp sonar returns come from a limited acoustic survey. They answer
different questions. None guarantees coverage in the field.
"""
from collections import Counter
import argparse
from pathlib import Path
import numpy as np
from shapely.geometry import box
from scipy.spatial import cKDTree
from sources_map import coordinates,source,survey_lines
from sea import ROT,H
from holdout import PICKS as COMPARE,SMALL
PICKS={**COMPARE,"E14":(14,24),"E24":(20,24),"E26":(16,26),"E28":(32,28),"E18":(8,18),"E16":(16,24),"E30":(16,30)}
from skyreport import coordinates as to_degrees
from ranking import Chart

ALL={**PICKS,**SMALL}


def sid():
    xy,old,z=coordinates()
    # Use the flat chart here since the endpoints and search boxes were
    # calculated in that frame. No further WGS84 reprojection.
    sb=(xy+[360.,0.]-H)*60@ROT.T
    tr=cKDTree(sb[z>0])
    name={int(i):row.split()[1] for row in source('sid.txt').read_text(errors='replace').splitlines()
          if len(row.split())>=2 and (i:=row.split()[0]).isdigit()}
    art=Chart()
    for key,pt in ALL.items():
        r=10 if key in PICKS else 5
        idx=(abs(sb-pt)<r).all(1)
        u=2*r*((np.arange(600)+.5)/600-.5)
        a=np.stack(np.meshgrid(u,u),-1).reshape(-1,2)
        fill=art.mask(*((a+pt)@ROT).T)
        d=tr.query(a+pt)[0]
        rad=np.minimum(r-abs(a).max(1),d)
        j=np.argmax(rad)
        print('area',key,'SID',sum(z[idx]>0),'of',idx.sum(),'share %',round(np.mean(z[idx]>0)*100,3),
               'gray %',round(100*fill.mean(),3),'largest blank radius NM',round(rad[j],3),
               'at',(a[j]+pt).round(3),'degrees',np.round(to_degrees(a[j]+pt),4),flush=True)
        print('  old IDs',[(int(i),name.get(int(i),'?'),n) for i,n in Counter(old[idx]).most_common(5)],
              'changes',sum(old[idx]!=z[idx]))


def index():
    # survey_lines returns geodesic coordinates. Reproject to the local
    # chart to compare with the same boxes used for mass computation.
    from shapely.ops import transform
    from sea import EARTH
    def local(x,y):
        a=np.stack([x,y],axis=-1)@ROT
        az=np.degrees(np.arctan2(*a.T))
        u,v,_=EARTH.fwd(np.full_like(az,H[0]),np.full_like(az,H[1]),az,np.linalg.norm(a,axis=1)*1852.)
        return (((np.column_stack([u%360,v])-H)*60)@ROT.T).T
    for layer in (1,7):
        lines=[(k,transform(local,q)) for k,q in survey_lines(layer,wide=True)]
        for key,p in ALL.items():
            r=10 if key in PICKS else 5
            t=np.array(p)
            b=box(*(t-r),*(t+r))
            crossing=[(k,round(q.intersection(b).length,3)) for k,q in lines if q.intersects(b)]
            print('index',layer,key,crossing)


def waitt():
    from waitt import ordered,inventory
    from contacts import CACHE
    from raw import UTM
    from opposite import survey
    tab=inventory()
    blocks=[]
    def unproject(x,y):
        a,b=UTM.transform(x,y,direction='INVERSE')
        return ((np.column_stack([a%360,b])-H)*60)@ROT.T
    for uid in ordered():
        tile=tab[uid]
        with np.load(CACHE/f'{uid}.npz') as f:current=f['items'][:,:4].astype(float)
        a,b=tile.locate(*(current[:,:2]+47.5).T)
        sb=unproject(a,b)
        blocks.append(np.column_stack([sb,np.full(len(current),uid),current[:,2]]))
    series=np.vstack(blocks)
    print('mosaic support bins',len(series))
    s=survey()
    points=unproject(*np.vstack([s.start,s.stop]).T)
    n=len(s.uid)
    from shapely import linestrings,distance
    chords=linestrings(np.stack((points[:n],points[n:]),1))
    for key,t in ALL.items():
        r=10 if key in PICKS else 5
        local=series[:,:2]-t
        d=np.linalg.norm(np.maximum(abs(local)-r,0),axis=1)
        m=np.argmin(d)
        clip=box(*(np.array(t)-r),*(np.array(t)+r))
        v=distance(chords,clip)
        print('survey',key,'nearest block centre to square NM',round(float(d[m]),4),'image',
              int(series[m,2]),'range of nonwhite pixels incl duplicates',
              [int(series[abs(local).max(1)<r+extra,3].sum()) for extra in [-.04,.04]],
              'nearest chord NM',round(float(v.min()),4),'UID',int(s.uid[v.argmin()]))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--waitt',action='store_true')
    k=p.parse_args()
    if k.waitt:waitt()
    else:sid();index()

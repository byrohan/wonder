"""Screen the 1969 Vedamore area in the original Mallet depth and intensity grids."""
import numpy as np
import pandas as pd

from fetch import CACHE,catalog,download
from grids import members,open_member
from echoes import patch
from inventories import gsi,nms,ukho,xy,nearest
from losses import sets,history
from navigation import association
from seabed import MAL
import scan


def distance(length,beam,nominal_L,nominal_B):
    return abs(np.log(length/nominal_L))+.5*abs(np.log(beam/nominal_B))


def shortlist(f,target,g,u):
    """Compare historical dimension pairs while holding the 1969 area fixed."""
    _,w=sets(g,u)
    h=history(w)
    w=w[w.wreck_id.isin(h.uid)&w.B.gt(0)&w.wreck_id.ne(target.wreck_id)]
    ok=(f.cover>=.8)&(f.depth>=4)&(f.hi>=.9)&(f.length>=12)&(f.score>=4)&(f.dm>200)
    s=f[ok]
    output=[]
    for radius in [1000,2000,3000,5000]:
        d=s[s.sep<=radius]
        best=d.loc[d.cost.idxmin()]
        scores=distance(d.length.to_numpy()[:,None],d.beam.to_numpy()[:,None],
                        w.L.to_numpy(),w.B.to_numpy())
        similar=scores.min(axis=0)<=best.cost+1e-9
        print('radius, eligible returns, lowest cost',radius,len(d),round(best.cost,4))
        for lo,hi in [(0,np.inf),(90,190),(120,150)]:
            keep=w.L.between(lo,hi).to_numpy()
            print('  controls',lo,hi,int((similar&keep).sum()),'of',int(keep.sum()))
        if radius in [1000,2000]:
            output.append(best.name)
    return output


def angle_counts(f,row):
    d=np.hypot(f.x-row.x,f.y-row.y)
    diff=abs((f.angle-row.angle+90)%180-90)
    ok=(d>100)&(d<=1000)&(f.aspect>=1.5)&(f.hi>=.8)&(f.length>=15)
    return int((ok&(diff<=15)).sum()),int(ok.sum())


def signals(f,ids,source):
    result={}
    for name in members(source):
        with open_member(source,name) as r:
            for i in ids:
                row=f.loc[i]
                a=patch(r,row.x,row.y)
                if a is None:
                    continue
                radius=np.hypot(*np.ogrid[-90:91,-90:91])*2.5
                core=a[radius<25]
                ring=a[(radius>100)&(radius<160)]
                assert np.isfinite(core).all() and np.isfinite(ring).all()
                result[i]=[np.percentile(t,98) for t in [core,ring]]
    return result


def main():
    legs=catalog()
    download(legs,'GRID_URL',MAL)
    scan.run(MAL)
    g,u=gsi(),ukho()
    mapped,target,fixes=association('VEDAMORE',g,u)
    f=pd.read_csv(CACHE/(MAL+'.csv')).sort_values('score',ascending=False,
                                                  kind='stable').reset_index(drop=True)
    f['dm']=np.minimum.reduce([nearest(f,d)[0] for d in [g,nms(),u]])
    f['sep']=np.linalg.norm(xy(f)-xy(fixes)[1],axis=1)
    f['cost']=distance(f.length,f.beam,target.L,target.B)
    candidates=shortlist(f,target,g,u)
    site=np.hypot(f.x-mapped.x,f.y-mapped.y).idxmin()
    ids=[site]+candidates
    source=download(legs,'BS_URL',MAL)
    bs=signals(f,ids,source)
    rows=[]
    for label,i in zip(['mapped site','1 km','2 km'],ids):
        t=f.loc[i]
        aligned,total=angle_counts(f,t)
        core,ring=bs[i]
        rows.append(dict(region=label,sep_km=t.sep/1000,length=t.length,beam=t.beam,
                    relief=t.hi,score=t.score,aligned=aligned,neighbours=total,
                    core98=core,ring98=ring,difference=core-ring))
    return pd.DataFrame(rows)


if __name__=='__main__':
    print(main().round(3).to_string(index=False))

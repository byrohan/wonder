"""Cross-year matches of seabed returns. Keep georeferenced rows local."""
import argparse
import re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from benchmark import PILOT
from extension import SURVEYS
from fetch import CACHE,catalog
from inventories import gsi,nms,ukho,nearest,xy
from regional import cohort

CASE=['CE07_02','KRY24_01']


def sample(keys):
    rows=[]
    for s in keys:
        df=pd.read_csv(CACHE/(s+'.csv'))
        if df.empty:
            continue
        f=df.sort_values('score',ascending=False,kind='stable').reset_index(drop=True)
        f['rank']=np.arange(1,len(f)+1)
        ix=(f.hi>=1)&(f.score>=4)&(f.cover>=.75)&(f.length>=15)&(f.depth>=5)
        a=f.loc[ix,['survey','rank','score','x','y','length','beam','hi',
                    'depth','angle','cover']].copy()
        if not len(a):
            continue
        a['year']=int(re.search(r'\d{2}',s)[0])
        a['neigh']=cKDTree(xy(f)).query_ball_point(xy(a),200,return_length=True)
        rows.append(a)
    f=pd.concat(rows,ignore_index=True)
    f['dm']=np.minimum.reduce([nearest(f,d)[0] for d in [gsi(),nms(),ukho()]])
    return f


def match(f):
    i,j=cKDTree(xy(f)).query_pairs(35,output_type='ndarray').T
    mask=f.year.values[i]!=f.year.values[j]
    a=f.iloc[i[mask]].reset_index(drop=True)
    b=f.iloc[j[mask]].add_suffix('2').reset_index(drop=True)
    p=pd.concat([a,b],axis=1)
    p['delta']=np.hypot(p.x-p.x2,p.y-p.y2)
    p['comb']=(p.score*p.score2)**.5/(1+np.log(p.neigh*p.neigh2))**.5
    p['axis_error']=abs((p.angle-p.angle2+90)%180-90)
    p['ratio']=np.maximum(p.length/p.length2,p.length2/p.length)
    return p.sort_values('comb',ascending=False,kind='stable')


def remote(p):
    return p[(p.dm>200)&(p.dm2>200)]


def consistent(p):
    return p[(p.delta<=10)&(p.neigh<=5)&(p.neigh2<=5)&(p.hi>1.5)&(p.hi2>1.5)
             &(p.axis_error<=12)&(p.ratio<=1.25)]


def describe(p):
    a=remote(p)
    b=consistent(a)
    return dict(pairs=len(p),remote=len(a),near_both=int(((p.dm<=100)&(p.dm2<=100)).sum()),
                consistent=len(b),elongated=int(((b.length/b.beam>=2.5)&
                                                  (b.length2/b.beam2>=2.5)).sum()))


def surroundings(row):
    for suffix in ['','2']:
        s=row['survey'+suffix]
        f=pd.read_csv(CACHE/(s+'.csv'))
        d=np.hypot(f.x-row['x'+suffix],f.y-row['y'+suffix])
        diff=abs((f.angle-row['angle'+suffix]+90)%180-90)
        for r in [500,1000,2000]:
            sel=(f.length>=15)&(f.aspect>=1.5)&(f.hi>=.8)&(d>50)&(d<=r)
            print(s,'radius, count, aligned, higher:',r,int(sel.sum()),
                  int((sel&(diff<=15)).sum()),int((sel&(f.hi>row['hi'+suffix])).sum()))


def shifted(f,draws=2048):
    """Offset each more recent survey coherently in a test for persistence.

    Preserve the pattern of later proposals. Compare only with earlier-year
    proposals, so each pair has exactly one chance to count in each draw.
    Use the original inventory labels. No mask correction at survey edges.
    """
    rng=np.random.default_rng(20261212)
    counts=np.zeros((draws,2),dtype=np.int64)
    for y in sorted(f.year.unique())[1:]:
        older=f[f.year<y]
        tree=cKDTree(xy(older))
        clean=cKDTree(xy(older[older.dm>200]))
        for _,a in f[f.year==y].groupby('survey'):
            centres=xy(a)
            ang=rng.uniform(0,2*np.pi,draws)
            radii=np.sqrt(rng.uniform(150**2,500**2,draws))
            offsets=np.column_stack([np.cos(ang),np.sin(ang)])*radii[:,None]
            for j in range(0,draws,32):
                out=centres[None,:,:]+offsets[j:j+32,None,:]
                counts[j:j+len(out),0]+=tree.query_ball_point(out,35,return_length=True).sum(axis=1)
                counts[j:j+len(out),1]+=clean.query_ball_point(
                    out[:,a.dm.to_numpy()>200],35,return_length=True).sum(axis=1)
    return counts


def main(stage,draws):
    if stage=='case':
        keys=CASE
    else:
        db=catalog()
        keys=list(PILOT)+SURVEYS+cohort(db)
        if stage=='all':
            import coastwise,shelf
            keys.extend(coastwise.selection(db)+shelf.selection(db))
        missing=[s for s in keys if not (CACHE/(s+'.csv')).exists()]
        if missing:
            print('Missing legs',missing)
        keys=[s for s in keys if s not in missing]
    f=sample(keys)
    p=match(f)
    print('legs, components, statistics',len(keys),len(f),describe(p),flush=True)
    if stage=='case':
        lead=remote(p).iloc[0]
        print('distance, lengths, widths, relief, difference of axes',
              np.round(lead[['delta','length','length2','beam','beam2','hi','hi2',
                             'axis_error']].to_numpy(float),2))
        surroundings(lead)
    if draws:
        a=shifted(f,draws)
        print('shifted means, 2.5th and 97.5th percentiles (all and remote)',
              np.round(a.mean(axis=0),2),np.percentile(a,[2.5,97.5],axis=0))
    return p


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['case','initial','all'])
    parser.add_argument('--draws',type=int,default=2048)
    a=parser.parse_args()
    main(a.stage,a.draws)

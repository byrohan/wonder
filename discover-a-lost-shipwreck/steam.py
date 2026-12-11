"""Test archive-to-component matches for historical steamship reports.

Dimensions and locality are used for prioritisation, never as evidence
of identity by themselves. Individual coordinates remain local.
"""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from fetch import CACHE,catalog
from inventories import gsi,nms,ukho,xy,nearest
from losses import sets,history
from benchmark import PILOT
from extension import SURVEYS
from regional import cohort
import coastwise,shelf


def legs(stage):
    db=catalog()
    if stage=='case':
        return ['CE04_05']
    keys=list(PILOT)+SURVEYS+cohort(db)
    if stage=='all':
        keys+=coastwise.selection(db)+shelf.selection(db)
    return keys


def inventory(g,u):
    _,b=sets(g,u)
    b=b[b.type.eq('steam ship')].reset_index(drop=True)
    positions=history(b)
    b=b[b.wreck_id.isin(positions.uid)].reset_index(drop=True)
    return b,positions


def blind(keys,dbs):
    rows=[]
    for s in keys:
        data=pd.read_csv(CACHE/(s+'.csv'))
        if not len(data):
            continue
        f=data.sort_values('score',ascending=False,kind='stable').reset_index(drop=True)
        idx=(f.cover>=.8)&(f.depth>=4)&(f.hi>=.9)&(f.length>=12)&(f.score>=4)
        t=f[idx].copy()
        if t.empty:
            continue
        t['rank']=t.index+1
        tree=cKDTree(xy(f))
        for r,name in [(200,'n200'),(500,'n500')]:
            t[name]=tree.query_ball_point(xy(t),r,return_length=True)
        t['dm']=np.minimum.reduce([nearest(t,d)[0] for d in dbs])
        rows.append(t[t.dm>200])
    return pd.concat(rows,ignore_index=True)


def matches(f,b,p):
    coo=cKDTree(xy(f)).sparse_distance_matrix(cKDTree(xy(p)),5000,output_type='coo_matrix')
    uid=p.uid.to_numpy()[coo.col]
    j=pd.Index(b.wreck_id).get_indexer(uid)
    assert (j>=0).all()
    candidates=pd.DataFrame(dict(i=coo.row,j=j,metres=coo.data))
    d=candidates.sort_values('metres',kind='stable').drop_duplicates(['i','j']).reset_index(drop=True)
    t=f.iloc[d.i].reset_index(drop=True)
    d['strength']=t.score/np.sqrt(1+np.log(t.n200*t.n500))/(1+d.metres/1200)
    d['length']=t.length
    d['beam']=t.beam
    d['ship']=b.name.to_numpy()[d.j]
    return d


def score(d,b):
    """Compute scores for every assignment of a historical length and beam."""
    L=b.L.to_numpy()
    B=b.B.to_numpy()
    width=np.where(B>0,abs(np.log(d.beam.to_numpy()[:,None]/np.maximum(.1,B))),.3)
    shape=abs(np.log(d.length.to_numpy()[:,None]/L))+.5*width
    return d.strength.to_numpy()[:,None]*np.exp(-shape/.65)


def ranked(f,b,p):
    d=matches(f,b,p)
    z=score(d,b)
    d['priority']=z[np.arange(len(d)),d.j]
    return d.sort_values('priority',ascending=False,kind='stable'),z


def simulate(d,b,z,draws=100000,stratify=False):
    rng=np.random.default_rng(18701019)
    m=d.sort_index().j.values
    n=len(b)
    ids=np.arange(n)
    # A historical record receives just one size pair per draw, even if
    # it has multiple early positions and several nearby proposals.
    bins=np.digitize(b.L,[50,80,110,150]) if stratify else np.zeros(n)
    groups=[ids[bins==g] for g in np.unique(bins)]
    best=np.zeros(draws)
    for i in range(0,draws,500):
        r=min(500,draws-i)
        perm=np.zeros((r,n),dtype=int)
        for group in groups:
            perm[:,group]=rng.permuted(np.tile(group,(r,1)),axis=1)
        case=z[np.arange(len(z)),perm[:,m]]
        best[i:i+r]=np.max(case,axis=1)
    print('within length groups' if stratify else 'all',
          'draws, at least observed maximum, percentiles (5/50/95)',draws,
          int((best>=d.priority.max()-1.e-10).sum()),np.round(np.percentile(best,[5,50,95]),4))
    return best


def main(stage,draws):
    dbs=gsi(),nms(),ukho()
    b,p=inventory(dbs[0],dbs[2])
    keys=legs(stage)
    f=blind(keys,dbs)
    d,z=ranked(f,b,p)
    print('surveys, historical reports, mentions, returns, pairs, linked records, linked returns',
          len(keys),len(b),len(p),len(f),len(d),d.j.nunique(),d.i.nunique(),flush=True)
    # Only publish the leading aggregate in the initial screen.
    lead=d.iloc[0]
    print('best proximity score, distance in km',round(lead.priority,4),round(lead.metres/1e3,3))
    if draws:
        for groups in [False,True]:
            simulate(d,b,z,draws,groups)
    return f,b,d


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['initial','case','all'])
    parser.add_argument('--draws',type=int,default=100000)
    a=parser.parse_args()
    main(a.stage,a.draws)

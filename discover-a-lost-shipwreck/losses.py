"""Exploratory association screen using archival positions, without printing locations."""
import re
import itertools

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from inventories import gsi, ukho, project, xy

FIX=re.compile(r'(?<![\d.])(\d{4}(?:\d{2})?(?:\.\d+)?)\s*N[,\s]+(0?\d{4}(?:\d{2})?(?:\.\d+)?)\s*W')


def parse(value):
    """Decode a two-degree-digit DDMM[.m] or DDMMSS[.s] component."""
    if len(value.split('.')[0]) in (5,7):
        value=value[1:]
    if len(value.split('.')[0])==6:
        m,sec=float(value[2:4]),float(value[4:])
    else:
        m,sec=float(value[2:]),0
    if not (0<=m<60 and 0<=sec<60):
        return np.nan
    return int(value[:2])+m/60+sec/3600


def canonical(name):
    s=re.split(r' \(| EX | / | OR ',name.upper())[0]
    s=re.sub(r'^(SS|MV|RMS|HMT|FV|SV|HMS|SS\.)\s+','',s)
    return re.sub('[^A-Z0-9]','',s)


def history(records):
    """Extract mentions, not presumed independent navigational observations."""
    rows=[]
    for t in records.itertuples():
        for j,(north,west) in enumerate(FIX.findall(t.surveying_details)):
            lat,lon=parse(north),-parse(west)
            if 48<lat<57 and -16<lon<-3:
                rows.append(dict(uid=t.wreck_id,seq=j,lat=lat,lon=lon))
    return project(pd.DataFrame(rows),'lon','lat')


def sets(g,u,strict=False):
    g=g.copy()
    u=u.copy()
    u['key']=u.name.map(canonical)
    u['L']=pd.to_numeric(u.length,errors='coerce')
    u['B']=pd.to_numeric(u.width,errors='coerce')
    named=u[(u.L>=18)&~u.name.str.contains(
        r'^$|UNKNOWN|UNIDENTIFIED|WRECK OF|UN-KNOWN|UN-NAMED|POSSIB|PROBAB|ASSUM|THOUGHT|MAY BE|\?',
        case=False)]
    active=named[~named.status.str.contains('dead|lifted')]
    dead=named[named.status.str.contains('dead') & ~named.key.isin(active.key)
               & ~named.key.isin(g.vesselname.fillna('').map(canonical))]
    if strict:
        # Exclude names also represented at a tentative location.
        dead=dead[~dead.key.isin(u.loc[~u.status.str.contains('dead|lifted'),'key'])]
    surveyed=g[g.vesselname.isna()&(g.wrecklen_m>8)&(g.wreckwid_m>0)].reset_index(drop=True)
    return surveyed, dead.reset_index(drop=True)


def pairs(a,b,modern=False,limit=5000):
    if modern:
        p=b[['x','y','wreck_id']].rename(columns={'wreck_id':'uid'})
    else:
        p=history(b)
    distance=cdist(xy(a),xy(p))
    i,k=np.where(distance<limit)
    ids=pd.Index(b.wreck_id)
    mapped=ids.get_indexer(p.uid.to_numpy()[k])
    assert (mapped>=0).all()
    table=pd.DataFrame(dict(i=i,j=mapped,m=distance[i,k]))
    return table.sort_values('m').drop_duplicates(['i','j']).reset_index(drop=True)


def score(L,B,L0,B0,dist,sl=.16,sb=.32,r0=250):
    """Descriptive penalty. L and B are measured footprints, L0/B0 reported vessel sizes."""
    width_error=np.where(np.isfinite(B0)&(B0>0),np.abs(np.log(B/np.maximum(B0,.01))),.2)
    return np.abs(np.log(L/L0))/sl + width_error/sb + np.log1p(dist/r0)


def values(a,b,p,**options):
    aa=a.iloc[p.i.to_numpy()]
    bb=b.iloc[p.j.to_numpy()]
    return score(aa.wrecklen_m.to_numpy(),aa.wreckwid_m.to_numpy(),bb.L.to_numpy(),
                 bb.B.to_numpy(),p.m.to_numpy(),**options)


def shuffle(a,b,p,kind,rep=100000):
    """Randomly relabel intact pairs of surveyed dimensions within fixed depth groups.

    Only the sites in the search window need sampled labels. Select these
    without replacement within each replicate and depth stratum.
    """
    rng=np.random.default_rng(20261211)
    codes=np.digitize(a.h2odepth_m.fillna(-1),[20,50,100,150]) if kind=='depth' else np.zeros(len(a))
    used,inv=np.unique(p.i,return_inverse=True)
    groups=[]
    for c in np.unique(codes[used]):
        groups.append((np.flatnonzero(codes[used]==c),np.flatnonzero(codes==c)))
    size=a[['wrecklen_m','wreckwid_m']].to_numpy(float)
    bb=b.iloc[p.j.to_numpy()]
    obs=values(a,b,p)
    thresholds=np.sort(obs)[:3]
    tally=np.zeros(len(thresholds))
    at_least=np.zeros(len(thresholds))
    for start in range(0,rep,1000):
        count=min(1000,rep-start)
        draw=np.empty((count,len(used)),dtype=int)
        for dest,pool in groups:
            keys=rng.random((count,len(pool)))
            draw[:,dest]=pool[np.argsort(keys,axis=1)[:,:len(dest)]]
        assigned=size[draw[:,inv]]
        loss=score(assigned[:,:,0],assigned[:,:,1],bb.L.to_numpy(),bb.B.to_numpy(),p.m.to_numpy())
        best=np.sort(loss,axis=1)[:,:len(thresholds)]
        tally+=(best[:,0,None]<=thresholds+1e-10).sum(axis=0)
        at_least+=(best<=thresholds+1e-10).sum(axis=0)
    return np.column_stack([tally/rep,at_least/rep])


def main():
    g,u=gsi(),ukho()
    a,b=sets(g,u)
    h=history(b)
    print('surveys, historical records, parsed mentions, records with mentions',
          len(a),len(b),len(h),h.uid.nunique())
    p=pairs(a,b)
    print('distinct pairs, sites, named records within 5 km',len(p),p.i.nunique(),p.j.nunique())
    loss=values(a,b,p)
    leaders=np.argsort(loss)[:3]
    ranks=[]
    for sl,sb,r0 in itertools.product([.08,.16,.24],[.16,.32,.48],[150,250,1000]):
        ranks.append(np.argsort(np.argsort(values(a,b,p,sl=sl,sb=sb,r0=r0)))[leaders]+1)
    ranks=np.array(ranks)
    out=pd.DataFrame(dict(loss=b.name.to_numpy()[p.j.to_numpy()[leaders]],
                          penalty=loss[leaders],best_rank=ranks.min(0),worst_rank=ranks.max(0)))
    for kind in ['all','depth']:
        out[[kind+'_min',kind+'_ordered']]=shuffle(a,b,p,kind)
    print(out.round(5).to_string(index=False))
    for mode,aa,bb in [('current_only',a,b),('strict_names',*sets(g,u,True))]:
        q=pairs(aa,bb,modern=mode=='current_only')
        idx=np.argsort(values(aa,bb,q))[:3]
        print(mode,'pairs',len(q),'top losses',bb.name.to_numpy()[q.j.to_numpy()[idx]].tolist())
    return out


if __name__=='__main__':
    main()

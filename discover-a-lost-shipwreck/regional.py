"""Serial, storage-bounded search of the remaining CE/CV/TC nominal 5 m UTM legs.

Keep source archives outside version control. By default delete only ZIPs fetched
by this invocation, and only after processing. No positions in printed results.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import time
from urllib.parse import urlparse

import numpy as np
import pandas as pd
from rasterio.windows import Window

from benchmark import PILOT, calculations
from extension import SURVEYS
from fetch import CACHE, catalog, download, get, WRECK, NMS, QUERY, UKHO
from grids import archive, members, open_member, projection, change
from inventories import gsi, nms, ukho, nearest
import scan

CORRECTED={"KRY15_01","KRY15_03","KRY15_04","KRY15_05"}


def cohort(legs):
    keys = [s for s,meta in legs.items()
            if s not in set(PILOT).union(SURVEYS)
            and re.fullmatch(r'(CV|TC|CE)\d{2}_\d{2}',s)
            and '_5m_' in meta['GRID_URL'] and 'U29N' in meta['GRID_URL']]
    return sorted(keys,key=lambda s:(-int(s[2:4]),s))


def tag(frame,dbs):
    f=frame.sort_values('score',ascending=False,kind='stable').reset_index(drop=True)
    for col,db in zip(('dg','dn','du'),dbs):
        f[col]=nearest(f,db)[0]
    f['dm']=f[['dg','dn','du']].min(axis=1)
    f['rank']=np.arange(1,len(f)+1)
    return f


def read_chip(r, x, y, radius=225):
    x,y=change(32629,projection(r),x,y)
    row,col=r.index(x,y)
    k=round(radius/np.mean(r.res))
    z=r.read(1,window=Window(col-k,row-k,2*k+1,2*k+1),boundless=True,
             fill_value=0,out_dtype='float32')
    z[(z>=-.2)|(z<=-500)|(z==r.nodata)]=np.nan
    return z


def save_chips(s,f):
    if f.empty:
        return
    near=f[f.dm<100].head(60)
    far=f[(f.dm>200)&(f.cover>=.85)&(f.depth>=8)]
    high=far[(far.hi>=1.5)&(far.aspect>=1.4)].sort_values('edge',ascending=False)
    subset=pd.concat([f.head(40),near,far.head(60),high.head(60)]).drop_duplicates()
    d={}
    for grid, group in subset.groupby("grid"):
        with open_member(archive(s),grid) as r:
            for t in group.itertuples():
                d[str(t.Index)]=read_chip(r,t.x,t.y)
    np.savez_compressed(CACHE/(s+'-relief.npz'),**d)


def process(s,dbs,extract=True):
    g,n,u=dbs
    scan.run(s)
    df=pd.read_csv(CACHE/(s+'.csv'))
    if (g.survey_id==s).any():
        stats=calculations(s,g,n,u)
    else:
        meta=json.loads((CACHE/(s+'.json')).read_text())
        stats=dict(survey=s,grids=len(meta),cells=sum(a['cells'] for a in meta),
                   km2=round(sum(a['km2'] for a in meta),3),proposals=len(df),
                   credited=0,covered=0,hit50=0,top10hit50=0,control_sets=0,
                   expected_hit50=0.)
    f=tag(df,dbs)
    stats['top_count']=min(len(f),10)
    stats['top10_near_any100']=int((f.dm[:10]<=100).sum())
    stats['remote200']=int((f.dm>200).sum())
    stats['screened']=0 if f.empty else int(((f.dm>200)&(f.hi>=2)&(f.cover>=.9)&(f.depth>=10)
                          &(f.length>=20)&(f.aspect>=1.6)&(f.score>=10)).sum())
    if extract:
        save_chips(s,f)
    return stats


def run(keys=None,keep=False,suffix='regional'):
    legs=catalog()
    # Some nominal 5 m links returned 404. These specific surveys have a
    # 2 m TIFF on the same GSI server. Preserve selection by catalogue ID.
    for s in CORRECTED:
        if s in legs and '_5m_' in legs[s]['GRID_URL']:
            legs[s]['GRID_URL']=legs[s]['GRID_URL'].replace('_5m_', '_2m_')
    get('gsi.zip',WRECK)
    get('nms.json', NMS, dict(QUERY,orderByFields="OBJECTID",resultRecordCount=4000))
    get('wrecks.raw',UKHO)
    dbs=gsi(),nms(),ukho()
    todo=keys or cohort(legs)
    print(len(todo),"surveys",todo,flush=True)
    last=None
    for i,s in enumerate(todo):
        out=CACHE/(s+'-'+suffix+'.json')
        if out.exists():
            continue
        path=CACHE/Path(urlparse(legs[s]['GRID_URL']).path).name
        existed=path.is_file()
        if not existed:
            # Space large downloads at least a minute apart.
            if last is not None:
                time.sleep(max(0,60-(time.monotonic()-last)))
            last=time.monotonic()
        print(time.strftime('%H:%M:%S'),i+1,s,flush=True)
        downloaded=False
        try:
            p=download(legs,'GRID_URL',s)
            downloaded=True
            with p.open('rb') as h:
                digest=hashlib.file_digest(h,'sha256').hexdigest()
            result=process(s,dbs)
            result.update(sha256=digest,source=p.name)
            out.write_text(json.dumps(result,indent=2))
            print('Complete',s,result['screened'],'for review',flush=True)
        except Exception as exc:
            print('Excluded',s,str(exc),flush=True)
        finally:
            if downloaded and not existed and not keep and path==p:
                path.unlink()
    report(todo,suffix)


def report(keys,suffix='regional'):
    paths=[CACHE/(s+'-'+suffix+'.json') for s in keys]
    rows=[json.loads(p.read_text()) for p in paths if p.exists()]
    if rows:
        table=pd.DataFrame(rows)
        print(table.select_dtypes('number').sum().round(3).to_string())
        print('Processed',len(rows),'of',len(keys),flush=True)
        return table


if __name__ == '__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('surveys',nargs='*')
    args.add_argument('--keep',action='store_true')
    args.add_argument('--summary',action='store_true')
    a=args.parse_args()
    if a.summary:
        report(a.surveys or cohort(catalog()))
    else:
        run(a.surveys,a.keep)

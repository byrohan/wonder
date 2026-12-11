"""Check GSI rows containing multiple or qualified survey identifiers.

Reruns the detector for the additional credit set. The eligibility rule
requires literal, complete tokens and deliberately leaves shorthand unresolved.
"""
import argparse
import json
from pathlib import Path
import re
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from benchmark import PILOT,covered,controls
from extension import SURVEYS
from fetch import CACHE,catalog,download,WRECK,get
from inventories import gsi,xy
from regional import cohort
import scan


def extra(g,s):
    token=r'(?<![A-Za-z0-9_])'+re.escape(s)+r'(?![A-Za-z0-9_])'
    return g[g.survey_id.fillna('').str.contains(token)&~g.survey_id.eq(s)]


def test(s,t):
    f=pd.read_csv(CACHE/(s+'.csv')).sort_values('score',ascending=False,kind='stable')
    pts=controls(t)
    ok=covered(s,pts)
    d=cKDTree(xy(f)).query(pts)[0]
    top=cKDTree(xy(f.head(10))).query(xy(t))[0]
    rows=[]
    for j,target in enumerate(t.itertuples()):
        bg=ok[j,1:]
        rows.append(dict(survey=s,ref=int(target.gsi_ref),valid=bool(ok[j,0]),
                    near=bool(d[j,0]<=50),top=bool(top[j]<=50),
                    control=float((d[j,1:][bg]<=50).mean()) if bg.any() else None))
    return rows


def report(keys):
    rows=[]
    for s in keys:
        p=CACHE/(s+'-extra.json')
        if p.exists():
            rows.extend(json.loads(p.read_text()))
    if not rows:
        return
    f=pd.DataFrame(rows)
    f['found']=f.near&f.valid
    f['first']=f.top&f.valid
    f['expected']=f.control.where(f.valid)
    for label,mask in [('pilot',f.survey.isin(PILOT)),('extension',f.survey.isin(SURVEYS)),
                       ('other',~f.survey.isin(list(PILOT)+SURVEYS)),('all',f.survey.notna())]:
        t=f[mask]
        u=t.groupby('ref')[['valid','found','first']].max()
        print(label,'legs, credits, valid, hits, top ten, shifted expectation',
              t.survey.nunique(),len(t),t.valid.sum(),t.found.sum(),t['first'].sum(),
              round(t.expected.sum(),3),'unique sites, covered, hits, top ten',len(u),*u.sum().tolist())
    return f


def run(summary=False):
    get('gsi.zip',WRECK)
    g=gsi()
    legs=catalog()
    keys=[s for s in list(PILOT)+SURVEYS+cohort(legs) if len(extra(g,s))]
    if not summary:
        last=None
        for s in sorted(keys,key=lambda s:s=='CV10_01'):
            path=CACHE/Path(legs[s]['GRID_URL']).name
            done=CACHE/(s+'-extra.json')
            if done.exists():
                continue
            exists=path.exists()
            if not exists:
                if last is not None:
                    time.sleep(max(0,105-(time.monotonic()-last)))
                last=time.monotonic()
            print(time.strftime('%H:%M:%S'),s,flush=True)
            src=download(legs,'GRID_URL',s)
            try:
                if not (CACHE/(s+'.csv')).exists():
                    scan.run(s)
                rows=test(s,extra(g,s))
                done.write_text(json.dumps(rows))
                print('tested',s,len(rows),flush=True)
            finally:
                if src==path and not exists:
                    src.unlink()
    return report(keys)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summary',action='store_true')
    run(parser.parse_args().summary)

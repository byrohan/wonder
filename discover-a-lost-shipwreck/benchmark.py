"""Check coverage, rank recovery and chance proximity without exporting positions."""
import json
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from fetch import CACHE
from grids import archive, members, open_member, projection, change
from inventories import gsi, nms, ukho, xy, nearest

PILOT = ('KRY10_01','CV14_03','CV10_01','CV12_02')


def controls(targets, n=512):
    # Per-target seed is fixed even when the catalogue row order changes.
    arrays = []
    for p in targets.itertuples():
        rng = np.random.default_rng(12600 + int(p.gsi_ref))
        a = rng.uniform(0,2*np.pi,n)
        r = np.sqrt(rng.uniform(300**2,1300**2,n))
        arrays.append(np.vstack(([p.x,p.y], np.column_stack((p.x+r*np.cos(a),p.y+r*np.sin(a))))))
    return np.array(arrays)


def covered(survey, points):
    """Valid depth at each test centre, union over all sheets of that survey."""
    src = archive(survey)
    ok = np.zeros(points.shape[:2],bool)
    for name in members(src):
        with open_member(src,name) as r:
            if max(r.res)>10.99:
                continue
            a,b=change(32629, projection(r),points[:,:,0],points[:,:,1])
            col,row = ~r.transform * (a,b)
            inside=(col>=0)&(col<r.width)&(row>=0)&(row<r.height)
            q=np.column_stack((a[inside],b[inside]))
            if len(q):
                v=np.array([z[0] for z in r.sample(q)])
                ok[inside] |= (v<-.2)&(v>-500)&(v!=r.nodata)
    return ok


def calculations(survey,g,n,u):
    stats=json.loads((CACHE/f"{survey}.json").read_text())
    f=pd.read_csv(CACHE/f"{survey}.csv").sort_values('score',ascending=False,kind='stable')
    tgt=g[g.survey_id.eq(survey)]
    points=controls(tgt)
    ok=covered(survey,points)
    dist=cKDTree(xy(f)).query(points)[0]
    top=cKDTree(xy(f.iloc[:10])).query(points)[0]
    # Equal target weights, conditional on having any valid-pixel controls.
    included=ok[:,0]
    rates=[]
    for i,mask in enumerate(ok[:,1:]):
        if included[i] and mask.any():
            rates.append((dist[i,1:][mask]<=50).mean())
    dmin=np.minimum.reduce([nearest(f,db)[0] for db in (g,n,u)])
    return dict(survey=survey,grids=len(stats),cells=sum(x['cells'] for x in stats),
                km2=round(sum(x['km2'] for x in stats),3),proposals=len(f),
                credited=len(tgt),covered=int(included.sum()),
                hit50=int(((dist[:,0]<=50)&included).sum()),
                top10hit50=int(((top[:,0]<=50)&included).sum()),
                control_sets=len(rates),expected_hit50=round(float(sum(rates)),3),
                top10_near_any100=int((dmin[:10]<=100).sum()),
                remote200=int((dmin>200).sum()))


def run(surveys):
    g,n,u=gsi(),nms(),ukho()
    for s in surveys:
        out=calculations(s,g,n,u)
        (CACHE/f'{s}-benchmark.json').write_text(json.dumps(out,indent=2))
        print(out,flush=True)


if __name__=='__main__':
    run(sys.argv[1:] or PILOT)

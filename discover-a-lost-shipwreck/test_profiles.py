"""Compare oriented height profiles against the original rank at a fixed budget."""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from extension import SURVEYS
from fetch import CACHE,catalog
from inventories import gsi,xy
from regional import cohort


def evaluate(keys):
    g=gsi()
    out=[]
    for s in keys:
        path=CACHE/(s+'.csv')
        if not path.exists():
            print('Missing survey',s)
            continue
        f=pd.read_csv(path).sort_values('score',ascending=False,kind='stable').head(40)
        if not len(f):
            continue
        f=f.reset_index(drop=True)
        t=pd.read_csv(CACHE/(s+'-profiles.csv'))
        assert np.array_equal(t['rank'].values,np.arange(1,len(f)+1))
        f['profile']=t.template
        noise=t['noise'].fillna(1.) if 'noise' in t else 1.
        f['combined']=f.score*t.template/(1+noise/.1)
        pts=xy(g[g.survey_id.eq(s)])
        ok=cKDTree(xy(f)).query(pts)[0]<=50
        a=dict(survey=s,screened=len(f),eligible=int(ok.sum()))
        base=None
        for key in ['score','profile','combined']:
            first=f.nlargest(10,key)
            hit=cKDTree(xy(first)).query(pts)[0]<=50
            a[key]=int(hit.sum())
            if base is None:
                base=hit
            else:
                a[key+'_gain']=int((hit&~base).sum())
                a[key+'_loss']=int((~hit&base).sum())
        out.append(a)
    return pd.DataFrame(out)


def main(stage):
    if stage=='initial':
        groups={'extension':SURVEYS,'regional':cohort(catalog())}
    else:
        import coastwise,shelf
        module={'coastal':coastwise,'shelf':shelf}[stage]
        groups={stage:module.selection(catalog())}
    for name,keys in groups.items():
        out=evaluate(keys)
        out.to_csv(CACHE/(name+'-shortlist.csv'),index=False)
        print(name,'nonempty legs',len(out),'of',len(keys))
        print(out.drop(columns='survey').sum().to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['initial','coastal','shelf'])
    main(parser.parse_args().stage)

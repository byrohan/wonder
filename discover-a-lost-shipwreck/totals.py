"""Reconcile the reported totals and check that no leg is counted twice."""
from pathlib import Path
import argparse
import json
import pandas as pd

from benchmark import PILOT
from extension import SURVEYS
from fetch import CACHE,catalog
from regional import cohort
import coastwise,shelf

COLUMNS=['grids','cells','km2','proposals','credited','covered','hit50','top10hit50',
         'control_sets','expected_hit50','top10_near_any100','remote200']


def summary(groups):
    items=[]
    seen=set()
    for name,a in groups.items():
        assert a.survey.is_unique and not (seen & set(a.survey))
        seen.update(a.survey)
        for x,y in [('top10hit50','hit50'),('hit50','covered'),('covered','credited'),
                    ('control_sets','covered'),('remote200','proposals')]:
            assert (a[x]<=a[y]).all(),(name,x,y)
        validate=a[a.control_sets!=a.covered]
        assert ((validate.control_sets==0)&(validate.covered==1)).all()
        eligible=a[a.control_sets==a.covered]
        counts=a[COLUMNS].sum().to_dict()
        counts['controlled_hits']=eligible.hit50.sum()
        counts['top_slots']=a.proposals.clip(upper=10).sum()
        items.append(dict(group=name,legs=len(a),**counts))
    out=pd.DataFrame(items)
    out.loc[len(out)]={'group':'all',**out.drop(columns='group').sum().to_dict()}
    for k in out.columns.difference(['group','km2','expected_hit50']):
        out[k]=out[k].astype(int)
    assert out.legs.iloc[-1]==len(seen)
    return out.round(3)


def original():
    return {k:pd.read_csv(Path('results')/(k+'.csv'))
            for k in ['pilot','extension','regional','coastal','shelf']}


def rerun():
    legs=catalog()
    groups={'pilot':PILOT,'extension':SURVEYS,'regional':cohort(legs),
            'coastal':coastwise.selection(legs),'shelf':shelf.selection(legs)}
    frames={}
    for name,keys in groups.items():
        rows=[]
        for s in keys:
            files=[CACHE/(s+'-'+kind+'.json') for kind in (
                   ['training','benchmark'] if name in ['pilot','extension'] else [name])]
            path=next((p for p in files if p.is_file()),None)
            if path is None:
                raise FileNotFoundError('No survey summary for '+s)
            row=json.loads(path.read_text())
            assert row['survey']==s
            rows.append(row)
        frames[name]=pd.DataFrame(rows)
    return frames


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',action='store_true')
    args=parser.parse_args()
    result=summary(rerun() if args.cache else original())
    print(result.to_string(index=False))
    if args.cache:
        pd.testing.assert_frame_equal(result,summary(original()))
        print('Recomputed group totals agree with the committed tables')

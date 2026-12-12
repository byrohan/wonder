"""Repeat the strongest shifted-year counterexample with independent draws."""
from quantify import *
from fleet import run as simulate
from experiments import prepare
def contrast(name,age,seed,year,n):
    a,z=readnear(file(name,n,year,seed=seed),200)
    s=score(z['T'],age)
    rows=[]
    for k,v in s.items():
        rows.append(dict(model=name,year=year,age=age,seed=seed,metric=k,
                         n=len(v),q01=round(np.quantile(v,.01),5),q05=round(np.quantile(v,.05),5),
                         median=round(np.median(v),5),min=round(np.min(v),5),below1=int(np.sum(v<=1)),below07=int(np.sum(v<=.7))))
    return rows
if __name__=='__main__':
    prepare(range(2012,2016),(15,))
    rows=[]
    for year in [2014,2012]:
        for name in ['nominal','left10','left20']:
            simulate(name,65536,year,threads=4,seed=99014)
            for age in [154,115,193]:
                rows.extend(contrast(name,age,99014,year,65536))
    export('calendar_repeat',rows)
    print(pd.DataFrame(rows).query('metric=="knots" and age==154').to_string(index=False))

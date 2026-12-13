"""Offline R18 audit and leave-one-drifter-out model choice."""
from collections import defaultdict,Counter
from statistics import mean,median
import csv


def read(k):
    with open('results/r18_'+k+'.csv') as f:
        return list(csv.DictReader(f))


x,s=read('paths'),read('scores')
assert len(x)==1140 and len(s)==40
assert sum(not r['error'] for r in x)==3
groups=defaultdict(list)
for r in x:
    if r['common']=='True':
        groups[r['state'],r['reverse'],r['model'],r['law']].append(r)
surface={}
for row in s:
    k=tuple(row[j] for j in ('state','reverse','model','law'))
    a=groups[k]
    ids=sorted(set(r['ID'] for r in a))
    assert len(ids)==int(row['ids']) and len(a)==int(row['n'])
    def avg(field):
        return {i:mean(float(r[field]) for r in a if r['ID']==i) for i in ids}
    d=avg('error')
    rest=avg('stationary')
    for g,t in [(d,'mean_km'),(rest,'frozen_km')]:
        assert abs(mean(g.values())-float(row[t]))<2e-6
    assert sum(d[i]<rest[i] for i in ids)==int(row['better'])
    for u in (50,100):
        assert sum(float(r['error'])<=u for r in a)==int(row['within'+str(u)])
    if k[:2]==('off','0') and k[-1]!='deep':
        assert float(row['lower'])<0<float(row['upper'])
        surface[k[2:]]=d
        baseline=rest
assert len(surface)==8
best=min(surface,key=lambda c:mean(surface[c].values()))
assert best==('g12','waves')
assert round(mean(surface[best].values()),2)==132.75
assert round(mean(baseline.values()),2)==178.21
assert round(min(median(float(r['error']) for r in groups[('off','0')+c]
    if r['start']=='0') for c in surface),2)==82.85
choices=[]
errors=[]
for i in sorted(baseline):
    law=min(surface,key=lambda c:mean(v for j,v in surface[c].items() if i!=j))
    choices.append(law)
    errors.append(surface[law][i])
    print(i,*law,'held out %.2f, stationary %.2f'%(errors[-1],baseline[i]))
print(Counter(choices),'mean held out',mean(errors),'mean at rest',mean(baseline.values()))
assert round(mean(errors),2)==144.67
assert Counter(choices)=={('glob','passive'):2,('g12','waves'):7}
print('R18 tables and buoy holdout checks passed')

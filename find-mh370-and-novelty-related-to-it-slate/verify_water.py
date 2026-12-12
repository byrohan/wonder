"""Offline checks of the saved distances and held-out residual test."""
import csv
from pathlib import Path
from math import hypot, sqrt
from statistics import median

def rows(file):
    with (Path('results')/file).open() as f:
        return list(csv.DictReader(f))

def main():
    fits=[a for a in rows('apr01.csv') if a['cases']=='all']
    assert sum(int(a['n']) for a in fits)==235224
    assert all(int(a['inside_glob'])==int(a['inside_g12'])==0 for a in fits)
    print('Smallest distance, km, by product and worst of two')
    for col in ['min_glob_km','min_g12_km','min_worst_km']:
        print(col,min(float(a[col]) for a in fits))
    shifted=[r for r in rows('apr01_residuals.csv') if int(r['inside_both'])]
    print('Hit-producing shifts',[(a['instrument'],a['photo'],a['inside_both']) for a in shifted])
    assert [a['photo'] for a in shifted]==['5847','5849']
    assert {a['instrument'] for a in shifted}=={'300234011279030'}
    drifters=rows('drifters.csv')
    for t0,t1 in [(0,21.25),(21.25,24.25)]:
        for model in ['glob','g12']:
            z=[float(a['error_km']) for a in drifters if a['state']=='on' and float(a['t0'])==t0 and
                float(a['t1'])==t1 and a['model']==model and int(a['depth'])==15 and float(a['add_pct'])==0]
            print('Buoy controls',t0,t1,model,len(z),median(z))
    a=rows('pairs.csv')
    num,den,x,y=0.,0.,[],[]
    for row in a:
        e,n,u,v=[float(row[k]) for k in ('east','north','de','dn')]
        x.append(hypot(e,n))
        y.append(hypot(e-u,n-v))
        num+=e*u+n*v
        den+=u*u+v*v
    rms=lambda z:sqrt(sum(t*t for t in z)/len(z))
    wins=sum(b<c for b,c in zip(y,x))
    assert len(x)==832 and wins==214 and abs(num/den+.001938)<1e-6
    print('Before, after RMS km',rms(x),rms(y),'optimum',num/den,'wins',wins,'of',len(a))
    assert rms(y)>rms(x)
    print('Pass')

if __name__=='__main__': main()

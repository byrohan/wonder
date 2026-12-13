"""Verify the time, space, motion, weighting and axis conventions."""
from pathlib import Path
import csv
import argparse
import numpy as np
from exposure import layers,DELAYS,AREA,RATE,centres,file,TESTS
from forty import table40


def check(n):
    cells,_=table40()
    data=[r for r in csv.DictReader(open('sources/forty_n20.csv')) if int(r['local'])==0]
    err=[]
    for i,(s,b) in enumerate(cells.astype(int)):
        f=np.load(file(s,b,n))
        m=f['fractions'].mean((-2,-1))
        for r in data:
            if int(r['rank'])!=i+1:continue
            k=RATE.index(int(r['wind']))
            j=np.where(DELAYS==float(r['delay']))[0][0]
            ref=np.array([float(r[x]) for x in ['24h','48h','7d','union']])
            err.append(m[k,j,:4]*100.-ref)
    print('grid',n,'errors pp vs forty.py',np.percentile(np.abs(err),[50,95,100]).round(6))
    for kind in ['24h','48h','end']:
        t=layers(n,True,1,kind)
        assert t.shape[0]==15
        assert np.isfinite(t[0]).sum()==40*n*n
        x,y=AREA[0],AREA[2]
        for s,b in cells.astype(int):
            a=(s-5-x)*n//10
            c=(b-5-y)*n//10
            with np.load(file(s,b,n)) as f:
                assert np.array_equal(t[:,c:c+n,a:a+n],f['fractions'][1,:,TESTS.index(kind)])
    if n==20: assert np.max(np.abs(err))<.0001


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--grid',type=int,default=10)
    check(p.parse_args().grid)

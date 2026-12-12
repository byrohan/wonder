"""Retrieve a continuous regional GlobCurrent history from time-major tiles.

A single pre-existing geographic chunk spans all five March releases and
their 508-day follow-up. Store the exact int16 values and avoid repeated calls.
"""
from datetime import date,timedelta
import argparse
import json
import numpy as np
import requests
from ocean import DATA,Ocean,URLS
from sources import digest

URLS['history']=URLS['globcurrent'].replace('arco-time','arco-geo').replace('timeChunked','geoChunked')
ROOT=DATA/'history'
EPOCH=date(1993,1,1)
FIRST=date(2012,3,6)
LAST=date(2017,8,3)
N=(LAST-FIRST).days+1
I0,I1=55,74   # 40 to 116 E
J0,J1=9,22    # 54 S to 2 S

class History(Ocean):
    def __init__(self):
        self.name='history'
        self.root=ROOT
        ROOT.mkdir(parents=True,exist_ok=True)
        self.client=requests.Session()
        self.meta=json.loads(self.get('.zmetadata'))['metadata']
        self.lon,self.lat,self.z,t=[self.chunk(k,'0') for k in ['longitude','latitude','elevation','time']]
        assert np.array_equal(self.z,[-15,0])
        self.k=(FIRST-EPOCH).days
        assert np.array_equal(np.datetime64('1950-01-01T00')+t[self.k:self.k+N].astype('timedelta64[h]'),
                              np.datetime64(FIRST)+np.arange(N).astype('timedelta64[D]'))
        for v in ['uo','vo']:
            assert self.meta[v+'/.zarray']['chunks']==[2264,1,16,16]
            assert self.meta[v+'/.zarray']['fill_value']==32767
            assert self.meta[v+'/.zattrs']['scale_factor']==.001
        assert self.k//2264==(self.k+N-1)//2264==3
        np.savez(ROOT/"axes.npz",x=self.lon[I0*16:I1*16],y=self.lat[J0*16:J1*16])

    def download_history(self,level=0):
        k=self.k%2264
        depth={0:1,15:0}[level]
        for j in range(J0,J1):
            for i in range(I0,I1):
                path=ROOT/f"tile-{level}-{j}-{i}.npy"
                if path.exists():
                    continue
                values=[]
                for var in ["uo","vo"]:
                    a=self.chunk(var,f'3.{depth}.{j}.{i}')[k:k+N,0]
                    assert a.shape==(N,16,16)
                    values.append(a)
                tmp=path.with_suffix('.tmp')
                with tmp.open('wb') as handle:
                    np.save(handle,np.stack(values,axis=-1),allow_pickle=False)
                tmp.replace(path)
            print('finished level',level,'band',j,'of',J1-1,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument("--level",type=int,choices=[0,15],default=0)
    args=p.parse_args()
    History().download_history(args.level)

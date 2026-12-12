"""Read Herbert v4 exports. Check trajectory identities and timestamps before reshaping."""
import csv, numpy as np
from datetime import date
import pandas as pd
from archive import FOLDER, get
CASES=dict(Feb25=154,Jan17=193,Apr5=115)
def tab(case):
    f=get('DTWscore_from'+case+'.csv')
    x=pd.read_csv(f).to_numpy(float)
    assert np.array_equal(np.sort(x[:,0]),np.arange(1,50001))
    return x[x[:,0].argsort(),1]
def isotope():
    a=pd.read_csv(get('Isotope_day2.csv')).dropna()
    b=pd.read_csv(get('Isotope_day_interpolate.csv'))
    return a,b
def pack(case):
    name=FOLDER/(case+'.npy')
    if name.exists():return np.load(name,mmap_mode='r')
    src=get('All_Drifters_Simulated_Trajectories_from'+case+'.csv')
    m=src.stat().st_size
    w=CASES[case]*2+1
    print(case,m,w,flush=True)
    t0=None
    offset=0
    temp=name.with_suffix('.tmp')
    a=np.lib.format.open_memmap(temp,mode='w+',dtype='f4',shape=(50000,w,3))
    for df in pd.read_csv(src,usecols=[0,1,2,3,4],chunksize=w*2000):
        if t0 is None:t0=df.iloc[0,4]
        ids=df.iloc[:,0].to_numpy().reshape(-1,w)
        n=ids.shape[0]
        assert (ids==np.arange(offset+1,offset+n+1)[:,None]).all(),(offset,ids[:3,:2])
        ts=df.iloc[:,4].to_numpy().reshape(-1,w)
        assert (ts==t0+43200*np.arange(w)).all(),ts[0,:5]
        a[offset:offset+n]=df.iloc[:,1:4].to_numpy().reshape(n,w,3)
        offset+=n
    assert offset==50000
    print(case,'UTC start/end',np.datetime64(int(t0),'s'),np.datetime64(int(ts[-1,-1]),'s'),flush=True)
    del a
    temp.rename(name)
    return np.load(name,mmap_mode='r')
if __name__=='__main__':
    import sys
    for case in sys.argv[1:]:
        a=pack(case)
        print(case,a.shape,np.isfinite(a).all(axis=1).sum(axis=0))

"""Repack cached regional fields for the native loop, verify both Zarr views."""
import argparse
from datetime import date,timedelta
from pathlib import Path
import numpy as np
from history import I0,I1,J0,J1,FIRST,LAST,N,ROOT
from sources import DATA,digest

def merge(z):
    x,y=[np.load(ROOT/'axes.npz')[k] for k in ('x','y')]
    assert np.array_equal(x,np.arange(40.125,116,.25))
    assert np.array_equal(y,np.arange(-53.875,-2,.25))
    path=ROOT/f'current{z}.npy'
    tmp=path.with_suffix('.part')
    output=np.lib.format.open_memmap(tmp,mode='w+',dtype='int16',shape=(N,len(y),len(x),2))
    for j in range(J0,J1):
        for i in range(I0,I1):
            a,b=(j-J0)*16,(i-I0)*16
            data=np.load(ROOT/f'tile-{z}-{j}-{i}.npy')
            assert data.shape==(N,16,16,2) and data.dtype==np.int16
            assert np.all((np.abs(data.astype(int))<=8000)|(data==32767))
            output[:,a:a+16,b:b+16]=data
    output.flush()
    del output
    tmp.replace(path)
    print(path,digest(path),flush=True)
    check(z)

def check(z):
    raw=np.load(ROOT/f'current{z}.npy',mmap_mode='r')
    ds=DATA/'globcurrent'
    if not (ds/'axes.npz').exists():
        return
    x,y=[np.load(ds/'axes.npz')[k] for k in ['x','y']]
    i,j=np.searchsorted(x,116),np.searchsorted(y,-11.)
    assert i==200 and j==156
    n=0
    for file in sorted(ds.glob(f'2014-??-??-{z}.npy')):
        d=(date.fromisoformat(file.name[:10])-FIRST).days
        u=raw[d,16:16+j,104:104+i].transpose(2,0,1)
        chk=np.where(u==32767,np.nan,u*.001).astype(np.float32)
        assert np.array_equal(chk,np.load(file)[:,:,:i],equal_nan=True),file
        n+=1
    print(n,'dates tested against the other Zarr view at',z,'m')

def wind():
    arrays=[]
    for year in range(FIRST.year,LAST.year+1):
        with np.load(DATA/'r2wind'/f'{year}.npz') as d:
            x,y=d['x'].astype(float),d['y'].astype(float)
            if not arrays:
                x0,y0=x,y
            assert np.array_equal(x,x0) and np.array_equal(y,y0)
            a=max(0,(FIRST-date(year,1,1)).days*4)
            b=(LAST-date(year,1,1)).days*4+4
            arrays.append(d['uv'][a:b])
    uv=np.concatenate(arrays)
    assert uv.shape==(N*4,34,62,2) and np.all(np.isfinite(uv))
    assert np.all(np.diff(x)==1.875) and np.all(np.diff(y)>1.9)
    np.save(ROOT/'r2.npy',uv.astype('float32'),allow_pickle=False)
    np.save(ROOT/'r2_y.npy',y,allow_pickle=False)
    print('wind',uv.shape,digest(ROOT/'r2.npy'))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--level',type=int,choices=[0,15])
    args=p.parse_args()
    wind()
    for d in [0,15] if args.level is None else [args.level]:
        merge(d)

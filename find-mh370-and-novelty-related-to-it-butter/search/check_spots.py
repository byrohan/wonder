"""Reference checks for the compiled screen and local percentiles. No new site coordinates."""
import numpy as np,pandas as pd
import rasterio as rio
from rasterio.windows import Window
from .spots import D,R,ROOT,calc,compile_filter
from .benchmark import norm

def reference(w):
    z=w.astype(int)
    center=z[4:-4,4:-4]
    if not np.all((center>=1)&(center<=255)):return [0,0,0,0]
    contrast=np.zeros((20,20),int)
    for d in (2,4):
        neighbours=np.array([np.roll(z,dx,axis=i)[4:-4,4:-4]for i in range(2)for dx in [-d,d]])
        diff=center-neighbours
        score=np.maximum(diff.min(0),-diff.max(0)).clip(min=0)
        score[np.any((neighbours<1)|(neighbours>255),axis=0)]=0
        contrast=np.maximum(contrast,score)
    top=np.sort(contrast.reshape(4,5,4,5).max(axis=(1,3)).ravel())
    sumdiff=sum(np.abs(np.diff(center,axis=i)).sum() for i in range(2))
    return [1,top[-4],top[-1],min(255,(sumdiff+190)//380)]
def test():
    rng=np.random.default_rng(370)
    f=compile_filter()
    for i in range(120):
        z=rng.integers(1,256,size=(28,28),dtype=np.uint16)
        if i%4==0:z[2:5,13]=256
        if i%3==0:z[:3]=0
        np.testing.assert_array_equal(calc(f,z,1,1)[0,0],reference(z))
    for k in ('gp','tow','auv','dhj'):
        for off in [0,10]:
            a=np.load(D/f'spots_{k}_{off}.npy',mmap_mode='r')
            with rio.open(ROOT/f'{k}.tif') as t:
                for i in rng.integers(0,len(a),size=16):
                    y,x=map(int,a[i,:2])
                    w=t.read(1,window=Window(x*20+off-4,y*20+off-4,28,28))
                    assert tuple(a[i,2:])==tuple(reference(w)[1:])
    a=rng.normal(14,3,(54,50));a[a<12]=np.nan
    score=norm(a)
    for i,j in np.argwhere(np.isfinite(score))[::11]:
        rows,cols=np.indices(a.shape)
        radius=np.maximum(abs(rows-i),abs(cols-j))
        bg=a[(radius>=2)&(radius<=5)&np.isfinite(a)]
        assert np.isclose(score[i,j],np.log(5+a[i,j])-np.log(5+bg).mean())
    print('120 synthetic tiles, 128 native reads, background tests passed')
def recap():
    a=pd.concat([pd.read_csv(p)for p in sorted(R.glob('bench_*.csv'))])
    b=a[(a.radius_m==150)&(a.stat=='fourth')]
    print(b[b.wreck>0][['wreck','name','layer','shift','pct_lower','at_least_as_high']].to_string(index=False))
    z=b.groupby(['layer','shift','wreck']).pct_lower.agg(['size','median','max',lambda v:(v>=99).sum()])
    z.columns=['locations','median_pct','top_pct','hits99']
    z.to_csv(R/'benchmark.csv',float_format='%.5f')
    qc=a[(a.radius_m==150)&(a.wreck>0)].pivot(index=['name','layer','shift'],columns='stat',values='pct_lower')
    print(qc.round(3).to_string());qc.to_csv(R/'wrecks.csv',float_format='%.4f')
if __name__=='__main__':test();recap()

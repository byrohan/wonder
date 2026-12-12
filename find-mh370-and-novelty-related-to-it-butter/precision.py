"""Assess time step sensitivity using identical launches and daily velocity draws."""
from fleet import *
from quantify import file
import pandas as pd
def ensemble(sub):
    p=MODELS['nominal']
    if not (F/'current15_2014.npy').exists():
        from experiments import prepare
        prepare(depths=(15,))
    inputs=field(read(2014,15),p,sub=sub)
    xy,b,cross=origins(8192,31003)
    # 256 per strip, equally spaced by index (independent of outcome)
    def part(k):
        pos=8192*k
        return runbatch(inputs,xy[pos:pos+256],31003*10**8+pos,p[4],p[5],True)[2]
    kernel()
    with ThreadPoolExecutor(max_workers=4) as ex:
        samples=np.concatenate(list(ex.map(part,range(24))))
    if file('nominal',8192,sub=sub).exists():
        with np.load(file('nominal',8192,sub=sub)) as f:
            a=f['out'].reshape(24,8192,-1)[:,:256,:].reshape(-1,9)
            valid=a[:,0]==0
            assert np.array_equal(samples[valid,-1],a[valid,2:4])
    return samples
def refine():
    rows=[]
    a=ensemble(2)
    for h in [4,8,16]:
        b=ensemble(h)
        for day in [1,7,14,30,60,90,120,180,270,365,450,508]:
            x,y=a[:,day].astype(float),b[:,day].astype(float)
            d=G.inv(*x.T,*y.T)[2]/1e3
            q=np.nanpercentile(d,[10,50,90])
            rows.append(dict(sub_coarse=h//2,sub_fine=h,day=day,common=int(np.isfinite(d).sum()),
                   km10=round(q[0],5),km50=round(q[1],5),km90=round(q[2],5),within50=int((d<=50).sum())))
        a=b
        print(pd.DataFrame(rows[-12:]).to_string(index=False),flush=True)
    export('path_separation',rows)
if __name__=='__main__':refine()

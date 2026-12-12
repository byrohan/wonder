"""Fresh numerical sample at already-selected launch positions. No new tuning."""
import time
import argparse
from concurrent.futures import ThreadPoolExecutor

from ensemble import *
from cloud_score import shift_pair

CONFIRM_N=65536
CONFIRM_SEED=630002
ITEMS=['glob_e','glob_w','g12_e','g12_w']


def run(rows,threads):
    goal,stop=targets()
    engine()
    for m in MODELS:
        for d in DEPTHS:grid(m,d)
    grid('wind')
    results=[]
    for (dep,sd,law),block in rows.groupby(['depth','rms_km','law']):
        alpha,r,f,angle,noise=parameters(CONFIRM_N,sd,law,CONFIRM_SEED)
        def worker(rec):
            point=np.array([rec.longitude,rec.latitude])
            shifted=shift_pair(goal,rec.shift_km)
            init=np.stack(WGS.fwd(np.full_like(r,point[0]),np.full_like(r,point[1]),alpha,r)[:2],axis=-1)
            counts=[]
            for m in MODELS:
                z=track(init,T0,stop[0],m,dep,f,angle,order=2,noise=noise,group=8)
                w=track(z,stop[0],stop[1],m,dep,f,angle,order=2,noise=noise[:,-1:],group=8)
                assert np.isfinite(z).all() and np.isfinite(w).all()
                for xy,target in zip([z,w],shifted):
                    keep=(abs(xy[:,0]-target[0])<.7)&(abs(xy[:,1]-target[1])<.6)
                    counts.append(int((distance(xy[keep],target)<=50).sum()))
            return dict(depth=dep,rms_km=sd,law=law,region=rec.region,shift_km=rec.shift_km,
                    lat_ref=rec.lat_ref,offset_nm=rec.offset_nm,selection=rec.value,
                    **dict(zip(ITEMS,counts)),n=CONFIRM_N,validation=min(counts)/CONFIRM_N)
        with ThreadPoolExecutor(threads) as pool:
            results+=list(pool.map(worker,block.itertuples(index=False)))
        print(dep,sd,law,flush=True)
    pd.DataFrame(results).to_csv(R/'cloud_confirm.csv',index=False,float_format='%.8f')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,default=2)
    rows=pd.read_csv(R/'wider.csv')
    run(rows.query("metric=='minimum' and -20 <= shift_km <= 80"),p.parse_args().threads)

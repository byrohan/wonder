"""Can retrospective weather select modern analogues for 1937 ship searches?

All performance scores exclude the entire test summer and any platform used
in it, including data from another summer recorded by the same platform.
"""
import argparse
import time
import numpy as np
from scipy.spatial.distance import cdist
from sample import Archive,by_group
from ocean_weather import ROOT,HORIZONS,LOC
from replay import ship_dist,records,flight_hits
from sea import ROT

SELECT=['gap','east','S']
INDEX=[list(LOC).index(k) for k in SELECT]
HOURS=['24h','48h','7d','end']
# Geographic length scales are in NM, winds in knots, SST in degrees C.
METHODS=('geo','month','winds','water','joint','gradient','wide','tight','uniform')
SCALES=np.array([180.,90., 4.,3.,5.,4.,6.,5.,6.,5.,6.,5.,6.,5.,.75,.75,.25,.45])


def load(step):
    with np.load(ROOT/f'analog{step}.npz') as f:return dict(f)


def encounter(d,step,n):
    path=ROOT/f'modern_{step}_{n}.npz'
    if path.exists():
        with np.load(path) as f:
            assert np.array_equal(f['times'],d['clock']) and np.array_equal(f['ids'],d['ids'])
            return f['scores']
    z=Archive()
    idx=d['idx']
    assert np.array_equal(z.t[idx],d['clock'])
    p=z.paths(idx)
    u=((np.arange(n)+.5)/n-.5)*20
    grid=np.stack(np.meshgrid(u,u),-1).reshape(-1,2)@ROT
    out=np.zeros((len(SELECT),len(idx),4))
    seg=records()
    for i,k in enumerate(INDEX):
        g=grid+d['target'][k]
        for lo in range(0,len(idx),160):
            v=p[lo:lo+160]
            dist=ship_dist(v,g,seg,7)
            hit=np.minimum.accumulate(dist[:,0],1)[:,[1,3,5,6]]<=49
            hit[:,-1]|=flight_hits(v,g)
            out[i,lo:lo+len(v)]=hit.mean(2)
        print('computed',SELECT[i],'20 NM square',flush=True)
    assert np.min(np.diff(out,axis=2))>=0
    scores=out.transpose(1,0,2).reshape(len(idx),-1)
    np.savez_compressed(path,scores=scores,times=d['clock'],ids=d['ids'])
    return scores


def kernels(X,Y):
    def dist(a,b):
        return cdist(X[:,a:b],Y[:,a:b],'sqeuclidean')
    geo=dist(0,2)
    hist=dist(2,6)
    during=dist(6,14)/4
    temperature=dist(14,16)/2
    grads=dist(16,18)
    wind=hist+during
    full=wind+temperature+grads
    for t in (geo,geo+hist,geo+wind,geo+temperature+grads,geo+full,
              geo+wind+grads,geo+full/4,geo+full*2,np.zeros_like(geo)):
        yield np.exp(-.5*t)


def obtain(d,y,weight,radius):
    scale=SCALES.copy()
    scale[:2]*=radius
    X=np.column_stack((d['xyz'],d['features']))/scale
    Z=np.column_stack((d['target'],d['conditions']))/scale
    ids,years=d['ids'],d['years']
    pred=np.zeros((len(y),len(METHODS),y.shape[1]))
    weights=np.zeros((len(Z),len(METHODS),len(y)))
    t0=time.monotonic()
    for yr in [*np.unique(years),1937]:
        test=np.flatnonzero(years==yr)
        use=~np.isin(ids,ids[test])
        assert not len(np.intersect1d(ids[use],ids[test]))
        assert yr not in years[use]
        a=X[use]
        b=y[use]
        group=ids[use] if weight=='id' else years[use]
        _,inv,num=np.unique(group,return_inverse=True,return_counts=True)
        base=1./num[inv] if weight!='start' else np.ones(len(group))
        if yr==1937:test=np.arange(len(Z))
        for j in range(0,len(test),96):
            q=test[j:j+96]
            r=Z[q] if yr==1937 else X[q]
            for k,w in enumerate(kernels(r,a)):
                w*=base
                w/=w.sum(1)[:,None]
                if yr==1937:weights[q,k]=w
                else:pred[q,k]=w@b
        print('test',yr,len(test),'excl IDs',len(np.unique(ids[~use])),
              'sec',round(time.monotonic()-t0,2),flush=True)
    assert np.allclose(weights.sum(2),1.)
    return pred,weights


def analyze(d,y,pred,w):
    years=d['years']
    ids=d['ids']
    # Squared vector error in knots for each horizon. For each square test
    # the mean squared error of the *fraction* of a uniform grid in reach.
    sq=(pred-y[:,None,:])**2
    loss=np.concatenate((sq[:,:,:8].reshape(*sq.shape[:2],4,2).sum(3),sq[:,:,8:]),axis=2)
    for label,sel in [('all',np.ones(len(ids),bool)),('local',np.linalg.norm(d['xyz'],axis=1)<=180)]:
        print('test scope',label,sel.sum(),'starts',len(set(ids[sel])),'IDs',len(set(years[sel])),'years')
        for name,group in [('yr',years),('ID',ids)]:
            m=by_group(loss[sel],group[sel])
            mse=m.mean(0)
            drop=(m.sum(0)-m)/(len(m)-1)
            delta=drop[:,:,:4]/drop[:,0:1,:4]-1
            for k,model in enumerate(METHODS):
                print(label,name,model,'vector RMSE kt',np.sqrt(mse[k,:4]).round(3),
                      'reach RMS % by square & time',(100*np.sqrt(mse[k,4:])).round(2).tolist())
                if k:
                    ratio=np.divide(mse[k],mse[0],out=np.full_like(mse[0],np.nan),where=mse[0]>0)
                    print('MSE change % vs geo',(100*(ratio-1)).round(1).tolist(),
                          'drop one vec range',np.round(100*np.stack((delta[:,k,:4].min(0),
                            delta[:,k,:4].max(0))),1).tolist(), 'summer/group wins',
                            (m[:,k,:4]<m[:,0,:4]).sum(0).tolist())
    for j,i in enumerate(INDEX):
        print('1937 target',SELECT[j])
        a=w[i]@y
        for k,model in enumerate(METHODS):
            v=w[i,k]
            yr=np.bincount(np.unique(years,return_inverse=True)[1],v)
            bu=np.bincount(np.unique(ids,return_inverse=True)[1],v)
            hits=y[:,8+j*4:12+j*4]
            held=np.stack([v[years!=b]@hits[years!=b]/v[years!=b].sum() for b in np.unique(years)])
            print(model,'eff IDs yrs',np.round([1/(bu@bu),1/(yr@yr)],2),'most wt yr',np.unique(years)[yr.argmax()],
                  round(yr.max(),3),'kt',a[k,:4].round(3),'reach %',np.round(100*(v@hits),2),
                  'drop min/max',np.round(100*np.stack([held.min(0),held.max(0)]),2).tolist())


def run(step,n,weight,radius):
    d=load(step)
    z=encounter(d,step,n)
    y=np.column_stack((d['truth'].reshape(-1,8),z))
    p=ROOT/f'cv_{step}_{n}_{weight}_{radius:g}.npz'
    if p.exists():
        with np.load(p) as f:pred,w=f['pred'],f['w']
    else:
        pred,w=obtain(d,y,weight,radius)
        np.savez_compressed(p,pred=pred,w=w)
    analyze(d,y,pred,w)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--step',type=int,choices=[6,24],default=24)
    p.add_argument('--side',type=int,default=20)
    p.add_argument('--weight',choices=['year','id','start'],default='id')
    p.add_argument('--radius',type=float,default=1.)
    a=p.parse_args()
    run(a.step,a.side,a.weight,a.radius)

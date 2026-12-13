"""Simple exact problem and half-step tests for the branch integrator."""
import numpy as np
from dispatch import kernel,states,branch,a,DESTINATIONS,SITES


def simple():
    n=60
    v=135.
    calm=np.zeros((4,35,39,2))
    x=np.zeros((n,39));x[:,6]=v
    y=np.zeros((n,37));y[:,12]=20+13/60
    y[:,36]=np.pi/2
    duration=np.arange(60,dtype=float)
    target=np.array([[45.,0.],[0.,60.]])
    out=np.empty((n,8))
    rc=kernel()(n,-337,0,2,.05,target,calm,np.zeros(2),y,x,duration,out)
    assert rc==0
    radius=(v*1852/3600)**2/(9.80665*np.tan(np.deg2rad(20)))/1852
    # Initial rightward flight. Quarter turn to s, remainder straight.
    expected=radius+duration*v/60-radius*np.pi*.5
    assert expected[1]>radius
    np.testing.assert_allclose(out[1:,0],expected[1:],atol=1.e-9)
    np.testing.assert_allclose(out[1:,1],radius,atol=1.e-9)
    np.testing.assert_allclose(out[0,:2],0)
    np.testing.assert_allclose(out[1:,6],np.hypot(np.maximum(45-expected[1:],0),radius),atol=1.e-8)
    print('exact quarter turn test, speed, radius, samples',v,radius,n)


def check():
    k='ENE18'
    _,_,x,y,g,raw=next(states(k,0,0,4000,a.Winds()))
    assert np.min(g[:,2])>=0
    idx=np.arange(len(x))[::3]
    for lab,t,p in DESTINATIONS:
        v=branch(k,y[idx],x[idx],g[idx,2],t,p)
        w=branch(k,y[idx],x[idx],g[idx,2],t,p,.025)
        # Perfect controller's action after reaching a target isn't a
        # physical prediction. Only its closest distance to that site
        # matters. Distances <1NM are counted as an arrival.
        if p:
            err=abs(v[:,6+t]-w[:,6+t])
            print(lab,len(v),'disagreement 10/20',[(np.sum((v[:,6+t]<r)!=(w[:,6+t]<r))).item()
                  for r in [10,20]],'90th and max closest NM',np.round(np.percentile(err,[90,100]),4))
        else:
            err=np.linalg.norm(v[:,:2]-w[:,:2],axis=1)
            dist=abs(v[:,6:]-w[:,6:])
            print(lab,len(v),'max NM endpoint/closest',np.round([err.max(),dist.max()],5))
            assert max(err.max(),dist.max())<.1


if __name__=='__main__':
    simple()
    check()

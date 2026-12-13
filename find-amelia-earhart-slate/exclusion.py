"""Fastest possible floating encounter in daylight from R284 squares."""
import numpy as np
from forty import table40
from sea import ROT
from replay import records


def minimum(centers,recs,reach=7,h=5):
    # Convert the cutter and all other vessels to square coordinates.
    r=recs[recs[:,7]<7]
    a=r[:,3:5]@ROT.T
    b=r[:,5:7]@ROT.T
    t=6*(r[:,0]+r[:,1])
    u=6*(r[:,0]+r[:,2])
    def val(f):
        p=(a-centers[:,None,:])+f[...,None]*(b-a)
        delta=np.maximum(abs(p)-h,0)
        return (np.hypot(*np.moveaxis(delta,-1,0))-reach)/np.maximum(t+(u-t)*f,1.e-10)
    # Distance to a convex set is convex. Subtracting a constant and
    # dividing by positive time preserves convex sublevel sets.
    z=np.zeros((len(centers),len(t)))
    q=z+1
    best=np.minimum(val(z),val(q))
    for _ in range(55):
        v=(2*z+q)/3
        w=(z+2*q)/3
        less=val(v)<val(w)
        z=np.where(less,z,v)
        q=np.where(less,w,q)
    f=(z+q)/2
    result=np.minimum(best,val(f))
    idx=result.argmin(1)
    return np.maximum(result.min(1),0),t[idx]+(u-t)[idx]*f[np.arange(len(f)),idx]


def main():
    centers,_=table40()
    for hours in (24,48):
        print(hours,'hours. Minimum kt for 7 NM reach, time since release. Lowest across variants for 10 NM.')
        v,at=minimum(centers,records(0.,hours))
        stack=[]
        for mode in ['jac','log28','log20','chart','evening','shore']:
            stack.append(minimum(centers,records(0.,hours,-6.,mode),10)[0])
        for j in [0,1,2,3,4,5,7,9,13,19,24,32,36]:
            print(j+1,*centers[j],round(v[j],3),round(at[j],2),round(np.min(stack,axis=0)[j],3))


if __name__=='__main__':
    main()

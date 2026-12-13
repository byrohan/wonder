"""Equal-stratum comparisons for dawn observation sensitivity."""
import argparse
import numpy as np
from morning import ROOT,SHOT,FORECASTS
from sight import FIELDS,SHAPE,LO,WINDOWS


def reduce_runs(count,step=.1,light=False,n=20000):
    root=ROOT/f'summary_{n}_{step:g}_{int(light)}'
    tables=[]
    for i in range(count):
        one=[]
        for k in FORECASTS:
            for j in (0,1):
                with np.load(root/f'{i}_{k}_{j}.npz') as f:
                    val=f['values']
                    a=f['grid'].astype(float)
                    if i==0 and k==next(iter(FORECASTS)) and j==0:
                        labels=f['names'].tolist()
                        maps=np.zeros((len(val),*SHAPE))
                    assert labels==f['names'].tolist()
                    for h,(key,loc) in enumerate(WINDOWS.items()):
                        x,y=loc-LO
                        r=5 if key in ('A','S10') else 10
                        chk=a[:,:,x-r:x+r,y-r:y+r].sum((2,3))
                        assert np.allclose(chk,val[:,:,2+h],rtol=1.e-6)
                    tot=val[:,:,FIELDS.index('ctr')]
                    assert np.all(tot>0)
                    maps+=(a/tot[:,:,None,None]).sum(1)/(count*len(FORECASTS)*4)
                    one.append(val/tot[:,:,None])
        tables.append(np.concatenate(one,1))
    return labels,np.stack(tables),maps


def sweep(m,r):
    c=np.pad(m,((1,0),(1,0))).cumsum(0).cumsum(1)
    h=2*r
    s=c[h:,h:]+c[:-h,:-h]-c[h:,:-h]-c[:-h,h:]
    ix=np.unravel_index(s.argmax(),s.shape)
    return np.array(ix)+LO+r,s[ix],s


def display(labels,v,m):
    print('ten-shot group errors',SHOT,'mean MAE RMS SD',np.round([SHOT.mean(),abs(SHOT).mean(),
          np.sqrt(np.mean(SHOT**2)),SHOT.std()],4))
    for j,name in enumerate(labels):
        b=v[:,j]
        p=b.mean((0,1))
        byseed=b.mean(1)
        a=np.mean(byseed[:,2]-byseed[:,4])
        dev=np.std(byseed[:,2]-byseed[:,4],ddof=1) if len(v)>1 else 0.
        s,win,g=sweep(m[j],10)
        small,best,_=sweep(m[j],5)
        print(name,'20NM',s,round(win*100,3),'10NM',small,round(best*100,3),
              'NW E S I S2 A S10 D8 early edge north',np.round(100*p[2:13],3).tolist(),
              'NW-S pp,seed sd',np.round(100*np.array([a,dev]),3),
              'turn s mean, b mean/sd, h, grid%',np.round([p[14],p[15],np.sqrt(p[19]-p[15]**2),
                             p[16],m[j].sum()*100],3))
        if name in ('sym','observed','fine','normal','twice','half'):
            print('  positive versus Baker',sum(byseed[:,2]>byseed[:,4]),'of',len(v))
            groups=b.reshape(len(v),len(FORECASTS),2,2,-1)
            for q,title in enumerate(FORECASTS):
                u=groups[:,q].mean((0,1,2))
                print(' ',title,'NW E S I D8',np.round(100*u[[2,3,4,5,9]],3),
                       'turn mean s,b and b sd',np.round([u[14],u[15],np.sqrt(u[19]-u[15]**2)],2))
            for q,h in enumerate(['chart','ship']):
                c=np.moveaxis(groups,q+2,0).reshape(2,-1,b.shape[-1]).mean(1)
                print(' ',h,'NW E S I',np.round(100*c[:,2:6],3).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--step',type=float,default=.1)
    p.add_argument('--light',action='store_true')
    a=p.parse_args()
    display(*reduce_runs(a.count,a.step,a.light,a.n))

"""Pick one 20 NM square according to a counterfactual clue, then test it."""
import argparse,csv
import numpy as np
from bearings import ROOT,NAMES,START,FILTERS,verify,COURSES
from orbits import LO
from skyreport import sweep,peak,coordinates

def load():
    h=[];d=[];total=0
    for i in [156,160,164,168]:
        with np.load(ROOT/f'n20000/{i}-4.npz') as f:
            q=f['h'].astype(float)
            verify(q,f['den']);h.append(q);d.append(f['den'])
            total+=int(f['total'])
    print('approaches',total)
    out=np.stack(h);den=np.stack(d)
    np.testing.assert_allclose(den[:,:,0],480.)
    return out,den


def mixture(h,d,weight):
    # Give each family equal mass per flight model before the pair of
    # distance conditions. Do not reweight clues after holding out seeds.
    v=np.array([1.-weight,weight])
    z=np.einsum('i,jiklsb->jklsb',v,h)
    m=(d*v[None,:,None]).sum(1)
    return z/m[:,:,None,None,None],m


def split(z):
    # z = four seed blocks x all clue labels x 2 NM cells
    maps=np.stack([sweep(a) for a in z])
    for j,label in enumerate(NAMES):
        f=maps[:,START[j]:START[j+1]]
        yield label,f
        if label.startswith('octant') or label=='axis13':
            for chance in [.5,.75]:
                # Equal confusion one sector either side. Circulant transition.
                q=chance*f+(1-chance)*.5*(np.roll(f,1,axis=1)+np.roll(f,-1,axis=1))
                yield label+'_'+str(int(100*chance)),q
        if label in ['halfNS','halfEW','sideB','sideS']:
            yield label+'_75',.75*f+.25*f[:,::-1]


def score(y):
    m=y.shape[1]
    result=[]
    for j in range(len(y)):
        train=np.delete(y,j,axis=0).mean(0)
        a=train.reshape(m,-1).argmax(1)
        held=y[j].reshape(m,-1)
        result.append(held[np.arange(m),a].sum())
    return np.array(result)


def study(file):
    h,d=load()
    rows=[];picks=[]
    for weight in [0.,.2,.5,1.]:
        dist,m=mixture(h,d,weight)
        for j,condition in enumerate(FILTERS):
            for label,y in split(dist[:,j]):
                v=score(y)
                if label=='none':base=v
                np.testing.assert_allclose(y.sum(1),sweep(dist[:,j,0]),atol=1.e-7)
                row=[weight,condition,label,len(y[0]),v.mean(),base.mean(),(v-base).mean(),(v-base).min(),
                     (v-base).max(),*v]
                rows.append(row)
                if label in ['none','octant13','axis13','halfNS','halfEW','route','range13','endurance','move','sidePair']:
                    print(weight,condition,label,'held %, gain pp',np.round([100*v.mean(),100*(v-base).mean()],3))
                if '_' in label:continue
                for idx,img in enumerate(y.mean(0)):
                    mass=dist[:,j,START[list(NAMES).index(label)]+idx].sum((1,2)).mean()
                    if mass==0:continue
                    p,v0=peak(img)
                    picks.append([weight,condition,label,idx,*p,*coordinates(np.array(p)),mass,v0])
    if file:
        with open(file+'.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['stepShare','filter','clue','bins','held','base','gain','gainLow','gainHigh','block1','block2','block3','block4'])
            w.writerows(rows)
        with open(file+'-centres.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(['stepShare','filter','clue','index','s','b','lat','lon','onGrid','captured'])
            w.writerows(picks)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out')
    study(p.parse_args().out)

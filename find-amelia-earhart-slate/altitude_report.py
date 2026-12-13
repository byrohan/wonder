"""Compare low-altitude wind policies on held-out approach samples."""
from altitude import ROOT,MODES,KEYS,SQUARES,LO
from skyreport import coordinates,sweep,peak,robust
from seareach import DIR,TAGS,VARIANTS,RATES
import numpy as np
import csv,argparse


def read(first=12,count=12,n=20000):
    stats=[];num=0;seeds=[]
    for i in range(first,first+count):
        with np.load(ROOT/f'n{n}/{i}.npz') as f:
            assert f['points'].tolist()==list(SQUARES) and f['keys'].tolist()==KEYS and f['modes'].tolist()==MODES
            if i==first:
                grid=np.zeros_like(f['maps'],dtype=float)
                hist=np.zeros_like(f['hist'],dtype=float)
            m=f['maps'].astype(float);h=f['hist'].astype(float)
            stats.append(f['stats'])
            assert np.min(m)>=0 and np.max(m.sum((3,4)))<1.00001
            grid+=m/count;hist+=h/count
            num+=int(f['num'])
            seeds.append(h.sum((3,4)))
    print('approaches',num,'mean clip max',np.stack(stats).mean(0)[:,:,0].max())
    return grid,hist,np.stack(stats).mean(0),np.stack(seeds)


def surface(hist):
    # Hit per unit simulated flight mass if material were to float.
    a=np.zeros((*hist.shape[:3],len(RATES),len(VARIANTS),len(TAGS)))
    for j,key in enumerate(SQUARES):
        for q in range(len(RATES)):
            with np.load(DIR/f'{key}_{q}.npz') as f:
                assert np.max(f['edges'])<.001
                a[:,:,j,q]=np.einsum('kfij,abij->kfab',hist[:,:,j],f['grid'].astype(float))
    return a


def summarize(grid,hist,stats,seeds,out=None):
    values=hist.sum((3,4));loss=surface(hist)
    assert np.all(loss<=values[:,:,:,None,None,None]+1.e-8)
    ix=TAGS.index('48h')
    u=loss[:,:,:,0,VARIANTS.index('gradient'),ix]
    fields=['fix','policy','s20','b20','lat','lon','peak20','grid','preS','preB','prePeak',
            'clip','early','north','highE','highN','finalS','finalB','ess',
            *SQUARES,*['hit48_'+s for s in SQUARES]]
    rows=[]
    primary=np.array([0,1,2,3])
    for j,k in enumerate(MODES):
        m=grid[:,j]
        one=sweep(m[:,0]);two=sweep(m[:,1])
        best=[]
        for i,fix in enumerate(KEYS):
            (s,b),mass=peak(one[i])
            (p,q),prev=peak(two[i])
            item=[fix,k,s,b,*coordinates((s,b)),mass,m[i,0].sum(),p,q,prev,*stats[i,j],
                   *values[i,j],*(u[i,j]/values[i,j])]
            assert len(fields)==len(item)
            rows.append(item);best.append([s,b,mass])
        for t,pt in enumerate(SQUARES.values()):
            x,y=(pt-LO-10)//2
            np.testing.assert_allclose(one[:,x,y],values[:,j,t],atol=1.e-8)
        z=np.stack(best);z[:,2]*=100
        print(k,'range s,b,max%',np.round(np.percentile(z,[0,100],axis=0),3).tolist(),
              'common, min relative, min max',robust(one,np.arange(len(KEYS))))
        print('  prior common',robust(two,np.arange(len(KEYS))))
        print('  B N east G N34 E24 E28 E18 E26 mean%',np.round(100*values[:,j].mean(0),3).tolist())
        print('  fixed four leaders',np.bincount(values[:,j,primary].argmax(1),minlength=4).tolist(),
              'hit48 conditional means %',np.round(100*(u[:,j]/values[:,j]).mean(0),3).tolist())
        for named in ('east','E24'):
            c=list(SQUARES).index(named)
            dif=seeds[:,:,j,c]-seeds[:,:,j,0]
            gain=values[:,j,c]-values[:,j,0]
            lossdiff=u[:,j,c]-u[:,j,0]
            q=np.divide(gain,lossdiff,out=np.full_like(gain,np.nan),where=lossdiff>0)
            print(' ',named,'vs B26 seed wins',int(np.sum(dif>0)),'of',dif.size,
                'differences pp min median max',np.round(100*np.percentile(gain,[0,50,100]),4),
                'break-even q',np.round(np.percentile(q,[0,50,100]),3))
            for frac in [0.,.25,.5,1.]:
                adjusted=values[:,j,:,None,None]-frac*loss[:,j,:,:,:,ix]
                d=adjusted[:,c]-adjusted[:,0]
                print('  q',frac,'all methods negative',int(np.sum(d<0)),'of',d.size,'range pp',np.round([100*d.min(),100*d.max()],3))
    if out:
        with open(out,'w',newline='') as f:
            w=csv.writer(f);w.writerow(fields);w.writerows(rows)
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=12)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--csv')
    z=p.parse_args()
    summarize(*read(z.first,z.count,z.n),z.csv)

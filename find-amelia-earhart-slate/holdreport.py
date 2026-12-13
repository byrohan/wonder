"""Evaluate the locked picks on later seeds, and combine flight and surface models."""
from holdout import PICKS,SMALL,KEYS,OUT,SHAPE,LO
from seareach import TAGS,VARIANTS,RATES,DIR
from reports import sweep
import argparse,csv
import numpy as np


def read(n=20000,count=12,first=12):
    rows=[]
    total=0
    for i in range(first,first+count):
        with np.load(OUT/f'n{n}_{i}.npz') as f:
            if i==first:
                labels=f['labels'].tolist()
                targets=f['targets'].tolist()
                maps=np.zeros_like(f['h'],dtype=float)
                delays=np.zeros_like(f['release'],dtype=float)
            assert f['fix'].tolist()==KEYS and labels==f['labels'].tolist()
            h=f['h'].astype(float);z=f['release'].astype(float)
            total+=int(f['num'])
            v=f['values'].transpose(1,2,0,3,4)
            rows.append(v)
            avg=v.mean((2,3))
            for j,(name,pt) in enumerate({**PICKS,**SMALL}.items()):
                r=10 if name in PICKS else 5
                x,y=pt-LO
                m=h[:,:,x-r:x+r,y-r:y+r].sum((2,3))
                np.testing.assert_allclose(m,avg[:,:,j],atol=2.e-8)
                if name in PICKS:np.testing.assert_allclose(z[:,j].sum((1,2)),m[:,0],atol=2.e-8)
            maps+=h/count
            delays+=z/count
    print('new weather indices and approach rows',total)
    return labels,targets,np.stack(rows),maps,delays


def validate(labels,targets,v,maps):
    for j,rule in enumerate(labels):
        for key,pt,r in [('B26',PICKS['B26'],10),('sw',SMALL['sw'],5)]:
            opt=[sweep(x,r)[:2] for x in maps[:,j]]
            scores=np.array([u[1] for u in opt])
            p=v[:,:,j,:,:,targets.index(key)].mean((0,2,3))
            disp=np.linalg.norm(np.array([u[0] for u in opt])-pt,axis=1)
            print(rule,key,'mass, efficiency % min median max',np.round(100*np.percentile(p,[0,50,100]),4),
                  np.round(100*np.percentile(p/scores,[0,50,100]),4),'centre distances NM',np.round([disp.min(),disp.max()],2))
            if j==0:print('case maxima',[q[0].tolist() for q in opt])
    print('min-max mass versus three alternative fixed choices across direct cases, paired seed deviations')
    for key in ['B26','N28','N34','east','G','B20','sw','nw','old']:
        sel=v[:,:,0,:,:,targets.index(key)]
        seed=sel.mean((2,3))
        comp=v[:,:,0,:,:,targets.index('B26' if key in PICKS else 'sw')].mean((2,3))
        print(key,'range %',np.round(100*np.percentile(seed.mean(0),[0,100]),4),'comparison wins out of',
              comp.size,int(np.sum(comp>seed)),'difference sd upper pp',
              round(float((comp-seed).std(0,ddof=1 if len(v)>1 else 0).max()*100),4))
    # Conditioning on one forecast can reverse a pooled ranking.
    modes=v[:,:,0].reshape(len(v),len(KEYS),5,2,2,-1)
    for axis in [2,3,4]:
        for group in range(modes.shape[axis]):
            q=np.take(modes,group,axis=axis).mean((0,2,3))
            dec=q[:,[targets.index(name) for name in ['B26','N28','east','G']]]
            print('axis',axis,'group',group,'B N E G mean %',np.round(100*dec.mean(0),4),
                  'leaders',np.bincount(dec.argmax(1),minlength=4))


def reach(mass,out=None):
    table=[]
    values={}
    for j,label in enumerate(PICKS):
        w=mass[:,j].sum((1,2))
        for c,rate in enumerate(RATES):
            with np.load(DIR/f'{label}_{c}.npz') as f:
                assert np.max(f['edges'])<.001
                q=np.einsum('kij,mtij->kmt',mass[:,j],f['grid'].astype(float))
            prop=q/w[:,None,None]
            values[label,c]=q,w
            for i,fix in enumerate(KEYS):
                for h,method in enumerate(VARIANTS):
                    table.append([label,fix,method,rate,w[i],*prop[i,h]])
            if rate==0:
                g=prop[:,VARIANTS.index('gradient')]
                print('surface',label,'range % by tag',np.round(100*np.array([g.min(0),g.max(0)]),5).tolist())
    if out:
        with open(out,'w',newline='') as f:
            wr=csv.writer(f);wr.writerow(['square','fix','weather','windage','mass',*TAGS]);wr.writerows(table)
    # Common q in [0,1] multiplies geometric opportunity. Max difference
    # against a competitor is at an endpoint for a given pair.
    for other in ('N28','N34','G','east','B20','N26','S22','N18'):
        for tag in ['48h','48h_dark','72h']:
            dif=[]
            for c in range(3):
                q,w=values['B26',c];a,b=values[other,c]
                dif.extend([np.broadcast_to(w[:,None]-b[:,None],(len(w),len(VARIANTS))),
                    w[:,None]-b[:,None]-q[:,:,TAGS.index(tag)]+a[:,:,TAGS.index(tag)]])
            r=np.stack(dif)
            print('margin',other,tag,'minimum pp',round(float(r.min()*100),5),'negative endpoints',
                  int((r<0).sum()),'of',r.size)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=12)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--csv')
    k=p.parse_args()
    *args,release=read(k.n,k.count,k.first)
    validate(*args)
    reach(release,k.csv)

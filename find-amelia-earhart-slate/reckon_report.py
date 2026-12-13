"""Report clock and fuel tests plus daylight ship opportunity."""
import numpy as np
import argparse,csv
from reckon import ROOT,COLS,AREAS,FIXES,FORECASTS,SAVE,LO
from seareach import DIR,TAGS,VARIANTS,RATES
from skyreport import sweep,peak
from coverage import run


def load(first=60,count=6,blocks=3,n=20000):
    v=[];g=[];h=[];num=0
    for i in range(first,first+count*blocks,count):
        with np.load(ROOT/f'n{n}/{i}-{count}.npz') as f:
            if not v:keys=f['labels'].tolist();grids=f['grids'].tolist();release=f['release'].tolist()
            assert f['labels'].tolist()==keys and f['grids'].tolist()==grids and f['release'].tolist()==release
            assert f['cols'].tolist()==COLS
            v.append(f['v'].reshape(count,5,2,len(keys),len(COLS)))
            g.append(f['h'].astype(float));h.append(f['hist'].astype(float));num+=int(f['total'])
    print('approaches',num)
    return keys,grids,release,np.stack(v),np.stack(g),np.stack(h).mean(0)


def opportunity(h,x,ids,output):
    losses=np.zeros((*h.shape[:2],len(RATES),len(VARIANTS),len(TAGS)))
    mass=h.sum((2,3))
    np.testing.assert_allclose(mass,x[:,:len(AREAS)],atol=2.e-8)
    for i,pt in enumerate(AREAS):
        for j in range(len(RATES)):
            with np.load(DIR/f'{pt}_{j}.npz') as f:
                assert np.max(f['edges'])<.001
                losses[:,i,j]=np.einsum('kij,abij->kab',h[:,i],f['grid'].astype(float))
    assert np.all(losses<=mass[:,:,None,None,None]+1.e-9)
    rows=[]
    for k,name in enumerate(ids):
        for j,rate in enumerate(RATES):
            for a,method in enumerate(VARIANTS):
                v=losses[k,:,j,a]
                for p,pt in enumerate(AREAS):
                    w=mass[k,p]
                    rows.append([name,pt,rate,method,w,*np.divide(v[p],w,out=np.zeros(len(TAGS)),where=w>0)])
    if output:
        with open(output+'-reach.csv','w',newline='') as stream:
            f=csv.writer(stream);f.writerow(['case','area','windage','method','mass',*TAGS]);f.writerows(rows)
    e=list(AREAS).index('E16')
    for mode in ['local','paired','carry']:
        for burn in (['nom','more','less'] if mode=='local' else ['nom']):
            for test in ['basic','both','soon']:
                ix=[i for i,s in enumerate(ids) if s.endswith(f'take_{burn}_{mode}_{test}')]
                v=losses[ix,:,:,:,TAGS.index('48h')]
                z=mass[ix,:,None,None]
                print('water',burn,mode,test,'EBNG %',
                      np.round(100*mass[ix][:,[e,0,1,2]].mean(0),3),'E hit range %',
                      np.round(100*np.percentile(v[:,e]/z[:,e],[0,100]),3),'E leads at q=0,.25,.5,1 of',len(ix)*12,
                      [int(np.sum((z-q*v)[:,e]>(z-q*v)[:,:3].max(1))) for q in [0,.25,.5,1.]])


def report(keys,ids,release,v,g,h,path,compute=True):
    m=v.sum((0,1,2,3))
    z=m[:,:-3]/m[:,[-1]]
    ess=m[:,-1]**2/m[:,-2]
    avg=m[:,-1]/np.prod(v.shape[:4])
    parent=m[:,-3]/np.prod(v.shape[:4])
    sub=np.array([keys.index(k) for k in ids])
    idx=np.array([keys.index(k) for k in release])
    maps=g.mean(0)/avg[sub,None,None]
    a=sweep(maps)
    split=np.stack([sweep(t) for t in g])
    for p,pt in enumerate(AREAS.values()):
        b,c=(pt-LO-10)//2
        np.testing.assert_allclose(a[:,b,c],z[sub,p],atol=1.e-7)
    rows=[]
    head=['case','optS','optB','best','grid','minEff','spread',*COLS[:-3],'parent','retained','ESS']
    for i,key in enumerate(keys):
        extra=['']*6
        if key in ids:
            j=ids.index(key)
            pt,best=peak(a[j]);b,c=(pt-LO-10)//2
            q=split[:,j]
            sel=q.reshape(len(q),-1).argmax(1)
            coords=LO+10+2*np.array(np.unravel_index(sel,q[0].shape)).T
            extra=[*pt,best,maps[j].sum(),(q[:,b,c]/q.max((1,2))).min(),np.linalg.norm(coords-pt,axis=1).max()]
        rows.append([key,*extra,*z[i],parent[i],avg[i],ess[i]])
        if key.startswith('base_') and (key.endswith('local_basic') or key.endswith('local_stat') or 'take_nom_local_' in key):
            print(key,'centre/best',extra[:2],round(extra[2]*100,3) if extra[2]!='' else '-',
              'E B N G %',np.round(100*z[i,[4,0,1,2]],2),'correction,early %, minutes',
              np.round([z[i,COLS.index('change')],100*z[i,COLS.index('early')],z[i,COLS.index('g')]],2),
              'retained %',round(100*avg[i],3),'ess',int(ess[i]))
    assert len(rows[0])==len(head)
    print('min ESS, max avg clip',ess.min(),z[:,COLS.index('clip')].max())
    if path:
        with open(path+'.csv','w',newline='') as stream:
            w=csv.writer(stream);w.writerow(head);w.writerows(rows)
    opportunity(h/avg[idx,None,None,None],z[idx],release,path)
    if not compute:return
    groups={p:[] for p in ['time','local','range','fuel','correction','stress']}
    for i,k in enumerate(ids):
        fix,update,burn,wind,test=k.split('_')
        if update=='take':
            if burn=='nom':groups['time'].append(i)
            if wind=='local':groups['local'].append(i)
            if test in ['both','joint']:groups['range'].append(i)
            if test=='basic':groups['fuel'].append(i)
        if test=='basic' and burn=='nom':groups['correction'].append(i)
        groups['stress'].append(i)
    for group in groups:
        for k in [1,2,3]:run(ids,groups,a,group,20,k)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--blocks',type=int,default=3)
    p.add_argument('--out')
    p.add_argument('--skip-plan',action='store_true')
    z=p.parse_args()
    report(*load(blocks=z.blocks),z.out,not z.skip_plan)

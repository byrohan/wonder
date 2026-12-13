"""Read the paired experiments and test dependence on search direction."""
import numpy as np
import csv,argparse
from profile_run import DIR,LOC,POINTS,FAV,RATES,CASES
from skyreport import sweep,peak,coordinates,LO,robust


def read(first,count,n,fast=False):
    area=DIR/f'run{n}_{int(fast)}'
    samples=[]
    for i in range(first,first+count):
        with np.load(area/f'{i}.npz') as f:
            if i==first:
                names=f['labels'].tolist();cols=f['cols'].tolist()
                m=np.zeros_like(f['grid'],dtype=float)
            assert f['labels'].tolist()==names and f['cols'].tolist()==cols
            maps=f['grid'].astype(float)
            m+=maps/count
            v=f['values'].transpose(1,0,2,3)
            assert v[...,-1].min()>0 and np.isfinite(v).all()
            avg=v.mean((1,2))
            for k,pt in enumerate(POINTS.values()):
                x,y=(pt-LO)//2
                np.testing.assert_allclose(maps[:,x-5:x+5,y-5:y+5].sum((1,2)),avg[:,k],atol=2.e-8)
            if not fast:
                with np.load(LOC/f'n{n}_0/{i}.npz') as old:
                    grid=old['h']
                    prior=old['names'].tolist()
                    dif=[]
                    for j,name in enumerate(names):
                        key,law,source,leg=name.split('_')
                        if source!='old':continue
                        rule={'sample':'level','0':'south','100':'north'}.get(leg,leg)
                        lab='_'.join([key,law,rule])
                        if lab not in prior:continue
                        dif.append(abs(maps[j]-grid[prior.index(lab)]).max())
                    assert max(dif)<1.e-8
                    print('seed',i,'control map matches',len(dif),'max abs',max(dif))
            samples.append(v)
    return names,cols,np.stack(samples),m


def table(names,cols,v,m,save=None):
    avg=v.mean((0,2,3));a=sweep(m)
    print('shape',v.shape)
    out=[]
    print('mean clip max',avg[:,cols.index('clip')].max(),'smallest stratum ESS',v[...,-1].min())
    for i,name in enumerate(names):
        (x,y),best=peak(a[i])
        sd=(v[:,i,:,:,0]-v[:,i,:,:,1]).mean((1,2)).std(ddof=int(len(v)>1))
        out.append([name,x,y,*coordinates((x,y)),best,m[i].sum(),sd,*avg[i]])
        if name.startswith('base_emp_') and name.endswith('_50'):
            print(name,x,y,np.round(100*np.r_[best,avg[i,:4],sd],4))
    if save:
        with open(save,'w',newline='') as f:
            w=csv.writer(f);w.writerow(['case','s20','b20','lat','lon','peak20','grid','sd_BN',*cols]);w.writerows(out)
    for fix in ['base_emp','jupiter_emp','southstar_emp','southstar_fine']:
        if not any(k.startswith(fix) for k in names):continue
        for label in ['old','Kanton','Tarawa','Funafuti','fresh','black','blend','local45','local200']:
            ix=[names.index(f'{fix}_{label}_{int(round(100*p))}') for p in RATES]
            diff=avg[ix,0]-avg[ix,1]
            print('direction',fix,label,'B26 minus N28 pp',np.round(diff*100,3).tolist())
        for j,rule in enumerate(['50','near','plan','local','none','part']):
            ix=[i for i,k in enumerate(names) if k.startswith(fix+'_') and k.endswith('_'+rule)
                and k.split('_')[2] in ('Kanton','Tarawa','Funafuti')]
            b=np.array([peak(a[i])[0] for i in ix])
            print('three sites',fix,rule,'best',b.tolist(),'B,N,G,E %',np.round(100*avg[ix,:4].mean(0),3))
    for keys in [['old'],['Kanton','Tarawa','Funafuti'],[q[0] for q in CASES]]:
        for law in ('emp','any'):
            ix=[i for i,k in enumerate(names) if k.endswith('_50') and k.split('_')[2] in keys
                and (law=='any' or k.split('_')[1]==law)]
            pt,ratio,low,high=robust(a,ix)
            print('portfolio',len(keys),law,len(ix),pt,'ratio low high %',np.round(100*np.array([ratio,low,high]),4))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--fast',action='store_true')
    p.add_argument('--csv')
    z=p.parse_args()
    table(*read(z.first,z.count,z.n,z.fast),z.csv)

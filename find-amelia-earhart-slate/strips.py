"""Fresh unbinned test of areas selected in plans.py.

Compare both long strips with fixed squares and a few displaced or
rotated versions. No tuning of their locations on these approach seeds.
"""
from focus import (ROOT as PREV,FORECASTS,FROZEN,generate_flights,assess,TEST,a,layers)
import numpy as np
import time,argparse,csv
ROOT=PREV.parent/'strips'
STRIPS={'adaptive':(6,20),'constant':(18,28),'absolute':(10,24)}
SQUARES={'mid':(20,28),'E16':(16,24),'E32':(24,32),'B26':(-48,-26),'G2':(88,-16),
         'altSquare':(4,20),'adjSquare':(6,20),'ctrlSquare':(10,28),'bestNorth':(88,-12),
         'steadySquare':(16,28),'pairEast':(18,26),'nearSquare':(10,22)}
WIDTHS=[0.,-3.,3.,-10.,10.]
FIELDS=[*SQUARES,'core','commonStrip','union','two','nearPair','intersection']
for key in STRIPS:
    FIELDS.extend([key,key+'M3',key+'P3',key+'M10',key+'P10',key+'SW',key+'NE'])
TAGS=['basic','wide','mi','nm','near','together','noChart','noSurvey','weak']


def marks(sb):
    s,b=sb.T
    d={k:(abs(sb-v)<10.).all(1) for k,v in SQUARES.items()}
    d['core']=d['E16']&d['E32']
    d['commonStrip']=(abs(s-12)<14)&(abs(b-24)<1)
    d['union']=d['E16']|d['E32']
    d['two']=d['pairEast']|d['G2']
    d['nearPair']=d['adjSquare']|d['bestNorth']
    for key,pt in STRIPS.items():
        x,y=(sb-pt).T
        for a,suffix in zip(WIDTHS,['','M3','P3','M10','P10']):
            c=np.cos(np.deg2rad(a));q=np.sin(np.deg2rad(a))
            d[key+suffix]=(abs(x*c+y*q)<20)&(abs(y*c-x*q)<5)
        d[key+'SW']=(abs(x)<20)&(abs(y+3)<5)
        d[key+'NE']=(abs(x)<20)&(abs(y-3)<5)
    d['intersection']=d['core']&d['adaptive']
    assert np.array_equal(d['commonStrip'],d['adaptive']&d['constant'])
    assert np.array_equal(d['intersection'],(abs(s-20)<6)&(abs(b-23.5)<1.5))
    return np.column_stack([d[k] for k in FIELDS])


def run(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    path=folder/f'{first}-{count}.npz'
    if path.exists() and not small:return
    atlas=layers()[1]
    view=np.stack([atlas[k] for k in ['main','rest0','weak']])
    met=a.Winds();t=time.monotonic();total=0;rows=[]
    ix=[TEST.index(u) for u in TAGS]
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                names=[];vals=[]
                for key,y,p,r,v,size in generate_flights(k,j,i,n,met,small):
                    w,data,_,_=assess(y,p,r,v,view)
                    new=w[:,ix].T@marks(y[:,:2])
                    for q in ['mid','E16','B26','G2']:
                        np.testing.assert_allclose(new[:,FIELDS.index(q)],data[ix,list(FROZEN).index(q)],atol=1.e-10)
                    vals.append(np.column_stack([new,data[ix,-2:]]))
                    names.extend([key+'_'+c for c in TAGS])
                if not rows:labels=names
                assert labels==names
                total+=size;rows.append(np.vstack(vals))
                print('strip',i,k,j,len(names),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=path.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,values=np.stack(rows),total=total)
    tmp.replace(path)
    print('complete',path,total,round(time.monotonic()-t,1),flush=True)


def report(file,count=4,n=20000):
    rows=[];total=0
    for i in range(172,172+4*count,count):
        with np.load(ROOT/f'n{n}/{i}-{count}.npz') as f:
            if not rows:keys=f['keys'].tolist()
            assert keys==f['keys'].tolist()
            rows.append(f['values'].reshape(count,5,2,len(keys),-1))
            total+=int(f['total'])
    print('fresh approaches',total)
    z=np.concatenate(rows)
    def collapse(dims):
        p=z.sum(dims)
        assert p[...,-1].min()>0.
        return p[...,:-2]/p[...,[-1]],p[...,-1]**2/p[...,-2]
    mass,ess=collapse((0,1,2))
    seed,_=collapse((1,2));met,_=collapse((0,2))
    i=FIELDS.index('adaptive')
    j=FIELDS.index('constant')
    q=FIELDS.index('altSquare');r=FIELDS.index('steadySquare')
    head=['case','ESS','winsAlt','winsSteady','winsG','winsB','foreAlt','foreSteady',*FIELDS]
    a=seed[:,:,i];b=seed[:,:,j]
    table=[]
    for k,key in enumerate(keys):
        values=[(a[:,k]>seed[:,k,q]).sum(),(b[:,k]>seed[:,k,r]).sum(),
                (a[:,k]>seed[:,k,FIELDS.index('G2')]).sum(),(a[:,k]>seed[:,k,FIELDS.index('B26')]).sum(),
                (met[:,k,i]>met[:,k,q]).sum(),(met[:,k,j]>met[:,k,r]).sum()]
        table.append([key,ess[k],*values,*mass[k]])
    if file:
        with open(file+'.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(head);w.writerows(table)
        with open(file+'-forecasts.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(['forecast','case',*FIELDS])
            for ix,k in enumerate(FORECASTS):
                for jx,key in enumerate(keys):
                    if key.endswith('_basic'):w.writerow([k,key,*met[ix,jx]])
    for filt in TAGS:
        for group in ['steady','all','carry','fixwind']:
            indexes=[]
            for l,key in enumerate(keys):
                fix,mode,policy,tag=key.split('_')
                if tag!=filt or (mode=='carry')!=(group=='carry'):continue
                if group=='steady' and policy!='open':continue
                if group=='fixwind' and policy!='fixwind':continue
                indexes.append(l)
            x=mass[indexes]
            wins=np.sum(np.array([table[t][2:8] for t in indexes]),0)
            print(filt,group,len(x),'seed and forecast wins',wins,'low med high %',
                  np.round(np.percentile(x[:,[i,q,j,r]],[0,50,100],axis=0)*100,3).T.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=172)
    p.add_argument('--count',type=int,default=4)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    p.add_argument('--out')
    z=p.parse_args()
    if z.out:report(z.out,z.count,z.n)
    else:run(z.first,z.count,z.n,z.small)

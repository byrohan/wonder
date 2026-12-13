"""Independent checks, fixed windows and grid optima on the orbit experiments."""
import argparse,csv
import numpy as np
from orbits import AREA,WIDE,BOX,WH,SHAPE
from skyreport import sweep,peak,coordinates


def read(first,count,n):
    folder=AREA/f'n{n}'
    maps={}
    tables=[]
    for i in range(first,first+count):
        with np.load(folder/f'{i}.npz') as f:
            if i==first:
                names=f['ids'].tolist()
                cols=f['cols'].tolist()
                idx={k:j for j,k in enumerate(names)}
            assert names==f['ids'].tolist() and cols==f['cols'].tolist()
            v=f['values']
            assert np.isfinite(v).all() and v[...,-2:].min()>0
            tables.append(v.transpose(1,0,2,3))
            for t,m in [('grids','h'),('wide','w')]:
                data=f[m].astype(float)
                for key,h in zip(f[t].tolist(),data):
                    assert 0<=h.min() and h.sum()<1.00001
                    if key not in maps:maps[key]=h/count
                    else:maps[key]+=h/count
                    if t=='grids':
                        check=v[:,idx[key]].mean((0,1))
                        for k,(r,c) in enumerate(BOX.values()):
                            if r%2 or c%2:continue
                            x,y=(r+180)//2,(c+120)//2
                            assert abs(check[k]-h[x-5:x+5,y-5:y+5].sum())<1.e-7
    return names,cols,np.stack(tables),maps


def best(h):
    if h.shape==WH:
        m=sweep(h[None],10)[0] # five 4 NM cells each side
        j=np.unravel_index(m.argmax(),m.shape)
        loc=WIDE+4*np.array(j)+10
        return *loc,m[j],h.sum()
    assert h.shape==SHAPE
    pt,mass=peak(sweep(h[None])[0])
    return *pt,mass,h.sum()


def report(names,cols,v,maps,csvpath=None):
    print('shape',v.shape)
    avg=v.mean((0,2,3))
    st=v.mean((2,3))
    fields=['case','s20','b20','peak20','coverage','seedsG','seedsE','seedsS','sdSG','minWeightESS']+cols
    rows=[]
    for i,k in enumerate(names):
        one=avg[i]
        sw=np.bincount(st[:,i,:3].argmax(1),minlength=3)
        sd=np.std(st[:,i,2]-st[:,i,0],ddof=int(len(v)>1))
        ess=v[:,i,:,:,-1].min()
        result=best(maps[k]) if k in maps else ('',)*4
        rows.append([k,*result,*sw,sd,ess,*one])
        if k not in maps:continue
        g=one[:5]
        x,y,t,h=result
        block=['circling','delay','shiftS','shiftB','r1928','dr2013','beyond100','beyond200']
        print(k,'peak',(x,y),round(100*t,3),'GES SW WestNW',np.round(100*g,3).tolist(),
              'seeds',sw.tolist(),'other',np.round(one[[cols.index(j) for j in block]],3).tolist(),
              'grid%',round(100*h,2),'minESS',round(ess,1))
    if csvpath:
        with open(csvpath,'w',newline='') as f:
            o=csv.writer(f);o.writerow(fields);o.writerows(rows)
    print('maximum average weather clips',avg[:,cols.index('clip')].max())
    print('minimum average effective weight count',avg[:,-1].min())
    # Compare rankings holding initial path rule, fix and precision fixed.
    for moving in ['gamma','near','plan']:
        for hold in ['straight','three','wait','late']:
            keys=[i for i,k in enumerate(names) if f'_{moving}_{hold}_' in k]
            leaders=np.bincount(avg[keys,:3].argmax(1),minlength=3)
            print('fixed GES leaders',moving,hold,len(keys),leaders.tolist())
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--csv')
    k=p.parse_args()
    report(*read(k.first,k.count,k.n),k.csv)

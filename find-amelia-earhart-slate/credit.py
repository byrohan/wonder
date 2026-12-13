"""What credibility does southwest Baker require for sonar away from Waitt?

A cross-check between R255 and R307 and the banked, timed flight model.
No null is inferred from image presence. All detection rates are hypothetical.
"""
import argparse,csv,time
import numpy as np
from holdout import (flights,KEYS,PICKS,OUT,SHAPE,LO,FORECASTS,a,ROT,Chart,opportunities)
from footprint import Footprint
from reports import sweep
from skyreport import coordinates

# Disjoint classes are uncovered, chart alone, Waitt alone, common.
SCENARIOS={
    'none':(0,0,0,0),'chart':(0,.9,0,.9),'waitt':(0,0,.9,.9),
    'common':(0,0,0,.9),'union':(0,.9,.9,.9),'waitt50':(0,0,.5,.5),
    **{f'extra{j}':(0,j/100,.9,.9) for j in [10,20,30,40,50,60]},
    'all30':(0,.3,.3,.3),'all50':(0,.5,.5,.5),
}
LOCK=PICKS['B26']


def empirical(k,j,i,n,met):
    from altitude import train,initial,aloft,scenario,fly
    rng=np.random.default_rng(775519+i*29+j)
    for ix,f,size in initial(k,j,i,n,met):
        x=f[2]
        idx=rng.integers(len(train()[1]),size=len(x))
        y=fly(f,scenario(x,aloft(x,j,met),idx,'paired'))
        yield ix,y,x[:,9:11],f[6],size


def aggregate(n,count,first,tiles,phase=.5,paired=False):
    tag='measured_' if paired else ''
    name=OUT/f'{tag}credit_{n}_{first}_{count}_{tiles}_{phase:g}.npz'
    if name.exists():
        with np.load(name) as f:
            assert f['models'].tolist()==KEYS and f['tests'].tolist()==list(SCENARIOS)
            return f['parts'],f['totals'],f['adjusted']
    start=time.monotonic()
    met=a.Winds();chart=Chart();fp=Footprint(tiles,phase=phase)
    parts=np.zeros((len(KEYS),4,*SHAPE))
    totals=np.zeros((len(KEYS),4))
    adj=np.zeros((len(KEYS),len(SCENARIOS),*SHAPE))
    survival=1.-np.array(list(SCENARIOS.values()))
    generator=empirical if paired else flights
    for i in range(first,first+count):
        ref=np.zeros((len(KEYS),2,*SHAPE))
        for k in FORECASTS:
            for j in (0,1):
                for ix,y,w,g,_ in generator(k,j,i,n,met):
                    pos=y[:,:2]
                    en=pos@ROT
                    gray=chart.mask(*en.T)
                    hit=fp.en(*en.T)>0
                    label=gray.astype(int)+hit*2
                    ok,light,_,bak,quiet,_=opportunities(y,None,g,gray)
                    q=w*(ok*bak*quiet*(1.-.9*light))[:,None]
                    q/=q.sum(0)
                    cell=np.floor(pos-LO).astype(int)
                    keep=((cell>=0)&(cell<SHAPE)).all(1)
                    flat=np.ravel_multi_index((label[keep],*cell[keep].T),(4,*SHAPE))
                    mass=np.stack([np.bincount(label,weights=u,minlength=4) for u in q.T])
                    # The denominator includes all weight outside the grid.
                    norm=mass@survival.T
                    assert norm.min()>0
                    total=2*2*len(FORECASTS)
                    for w0,norm0 in zip(q.T,norm):
                        h=np.bincount(flat,weights=w0[keep],minlength=np.prod(SHAPE)*4).reshape(4,-1)/total
                        parts[ix]+=h.reshape(4,*SHAPE)/count
                        a0=((survival/norm0[:,None])@h).reshape(len(survival),*SHAPE)
                        adj[ix]+=a0/count
                        ref[ix]+=a0[:2]
                    totals[ix]+=mass.sum(0)/(total*count)
                print('credit',i,k,j,round(time.monotonic()-start,1),flush=True)
        if paired:
            from altitude import ROOT,MODES
            with np.load(ROOT/f'n{n}/{i}.npz') as f:
                pooled=ref.reshape(len(KEYS),2,190,2,120,2).sum((3,5))
                np.testing.assert_allclose(pooled,f['maps'][:,MODES.index('paired')][:,[1,0]],rtol=1.e-6,atol=1.e-10)
        else:
            with np.load(OUT/f'n{n}_{i}.npz') as f:
                np.testing.assert_allclose(ref,f['h'][:,[1,0]],rtol=1.e-6,atol=1.e-10)
    np.testing.assert_allclose(totals.sum(1),1.)
    np.testing.assert_allclose(parts.sum(1),adj[:,0],atol=1.e-10)
    tmp=name.with_suffix('.part.npz')
    np.savez_compressed(tmp,models=KEYS,tests=list(SCENARIOS),parts=parts,totals=totals,adjusted=adj)
    tmp.replace(name)
    return parts,totals,adj


def critical(A,B,ratio,r=10,lock=LOCK):
    # Solve A0 - d B0 >= ratio (Ai - d Bi) for EVERY eligible square i.
    # A and B are whole-model prior and decrement measures per 1 NM cell.
    v=sweep(A,r)[2];w=sweep(B,r)[2]
    origin=LO+r
    point=tuple(lock-origin)
    delta=v-v[point]/ratio
    c=w-w[point]/ratio
    good=c>1.e-12
    lower=np.divide(delta,c,where=good,out=np.full_like(c,-np.inf))
    upper=np.divide(delta,c,where=c< -1.e-12,out=np.full_like(c,np.inf))
    j=np.unravel_index(lower.argmax(),c.shape)
    lo=max(0.,lower[j])
    hi=min(1.,upper.min())
    if lo>hi+1.e-10 or np.any((abs(c)<=1.e-12)&(delta>1.e-12)):
        return np.nan,np.nan,None
    for z in [lo,hi]:
        val=sweep(A-z*B,r)[1]
        assert v[point]-z*w[point]>=ratio*val-1.e-10
    if lo>1.e-7:
        d=lo-1.e-7
        assert v[point]-d*w[point]<ratio*(v[j]-d*w[j])
    return lo,hi,origin+np.array(j)


def report(parts,totals,adj,output=None,label0='B26'):
    lock={'B26':LOCK,'E16':(16,24),'E26':(16,26),'E14':(14,24)}[label0]
    print('prior % uncovered, gray only, Waitt only, both min, mean, max')
    print((100*np.stack([totals.min(0),totals.mean(0),totals.max(0)])).round(4))
    rows=[]
    for j,name in enumerate(SCENARIOS):
        results=[]
        for label,m in zip(KEYS,adj[:,j]):
            pt,best,grid=sweep(m,10)
            value=grid[tuple(lock-LO-10)]
            vals=[value,best,value/best,np.linalg.norm(lock-pt)]
            results.append(vals)
            rows.append([label,name,*pt,*coordinates(pt),*vals])
        print(name,label0,'optimum, efficiency %, distance NM ranges',
             np.round(np.percentile(results,[0,100],axis=0)*[100,100,100,1],4).tolist(),
             'average map peak',sweep(adj[:,j].mean(0),10)[0])
    if output:
        with open(output,'w',newline='') as f:
            w=csv.writer(f);w.writerow(['case','support','s','b','lat','lon',label0,'peak','relative','distance']);w.writerows(rows)
    for ratio in (.95,.98,.99):
        for name,b0,b1 in [('gray',[0,0,0,0],[0,1,0,1]),('union',[0]*4,[0,1,1,1]),
                 ('waitt',[0]*4,[0,0,1,1]),('other50',[0,0,.5,.5],[0,1,0,0]),
                 ('other90',[0,0,.9,.9],[0,1,0,0])]:
            x=[critical(np.einsum('i,ijk->jk',1.-np.array(b0),u),np.einsum('i,ijk->jk',b1,u),ratio,lock=lock) for u in parts]
            y=np.array([r[0] for r in x])
            j=np.isfinite(y)
            print('threshold',ratio,name,'possible',int(j.sum()),'of',len(y),
                np.round(np.percentile(y[j],[0,50,100])*100,4) if j.any() else '',
                'hardest feasible',KEYS[np.nanargmax(y)] if j.any() else '',
                x[np.nanargmax(y)][2] if j.any() else '')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--first',type=int,default=12)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--tiles',type=int,default=100)
    p.add_argument('--phase',type=float,default=.5)
    p.add_argument('--csv')
    p.add_argument('--paired',action='store_true')
    p.add_argument('--lock',choices=['B26','E16','E26','E14'],default='B26')
    z=p.parse_args()
    report(*aggregate(z.n,z.count,z.first,z.tiles,z.phase,z.paired),z.csv,z.lock)

"""Best common windows with exact per-case normalization and active cases."""
import argparse
import json
import numpy as np
from pathlib import Path
from skyreport import read as read_sky,sweep,coordinates
from orbit_report import read as read_orbits
from pack_check import cut
from bundle import solve,check,matrices
from course_run import LO,ROOT

OUT=ROOT/'coverage'
OFFSETS=['aimNorth','aimSouth','noSkyNorth','noSkySouth']


def collect(first=0,count=12,circles=False):
    names,fields,v,sky=read_sky(first,count)
    labels=[]
    groups={q:[] for q in ['direct','allfix','precision','turns','forecast','heading','circles','combined']}
    def row(k,*sets):
        for q in sets:groups[q].append(len(labels))
        labels.append(k)
    grids=[]
    for i,k in enumerate(names):
        fix,law,policy=k.split('_')
        if policy=='single':continue # wide, usually mostly off-grid
        sets=['heading']
        if policy not in ['none','half','part']:
            sets.extend(['forecast','combined'])
        if policy in ['near','level','north','south']:sets.append('turns')
        if policy=='level':
            sets.append('precision')
            if law=='emp':
                sets.append('allfix')
                if fix not in OFFSETS:sets.append('direct')
        row('sky_'+k,*sets)
        grids.append(sky[i])
    if circles:
        c,_,_,m=read_orbits(first,count,20000)
        for name,h in m.items():
            if name.split('_')[2]=='single':continue
            row('radio_'+name,'circles','combined')
            grids.append(h)
    return labels,groups,np.stack(grids)


def generate(labels,groups,data,side,old):
    a=sweep(data,side)
    labels=labels.copy();groups={k:v.copy() for k,v in groups.items()}
    if old:
        # Previous models used 1 NM bins. Retain exactly those centres
        # also on our new grid, keeping their original denominators.
        names,prev=matrices('broad',side//2)
        assert len(names)==27
        prev=prev[:,::2,::2]
        groups['combined'].extend(range(len(a),len(a)+len(prev)))
        labels+=['old_'+s for s in names]
        a=np.concatenate([a,prev])
    return labels,groups,np.maximum(a,0.)


def active(A,side,k,den):
    width=side//2
    # The optimum on a subset gives an upper bound on the attainable
    # minimum over all cases. Add a witness when the bound is loose.
    if k==1:
        z=(A/den[:,None,None]).min(0)
        return np.array([np.unravel_index(z.argmax(),z.shape)]),z.max(),[]
    use=[0]
    while True:
        score,plan,opt,_=solve(A[use],width/2,k)
        np.testing.assert_allclose(score,den[use],atol=1.e-11)
        result=check(plan,width/2,A)/den
        low=int(result.argmin())
        assert result[low]<=opt+1.e-11
        if result[low]>=opt-1.e-11:return plan,opt,use
        assert low not in use
        use.append(low)


def run(labels,groups,data,name,side,k):
    ids=groups[name]
    keys=[labels[i] for i in ids]
    A=data[ids]
    den=np.concatenate([cut(A[i:i+24],side//2,k) for i in range(0,len(A),24)])
    assert den.min()>0
    plan,eff,used=active(A,side,k,den)
    values=check(plan,side/4,A)
    rel=values/den
    assert abs(rel.min()-eff)<1.e-9
    at=LO+side//2+2*plan
    print('RESULT',name,len(ids),side,k,'points',at.tolist(),'eff %',round(100*eff,4),
        'min, median, max %',np.round(100*np.percentile(values,[0,50,100]),4).tolist(),
        'worst',keys[rel.argmin()],flush=True)
    return dict(group=name,cases=len(ids),side=side,n=k,choice=at.tolist(),efficiency=float(eff),
             latlon=[list(coordinates(p)) for p in at],limits=[float(values.min()),float(values.max())],
             binding=keys[rel.argmin()],active=[keys[i] for i in used],
             mass=dict(zip(keys,values.tolist())),best=dict(zip(keys,den.tolist())))


def main(groups,circles,old,first,count,sides):
    raw=collect(first,count,circles)
    OUT.mkdir(exist_ok=True,parents=True)
    for side in sides:
        inputs=generate(*raw,side,old)
        for group in groups:
            for n in [1,2,3]:
                path=OUT/f'{group}-{side}-{n}-{first}-{count}-{int(circles)}-{int(old)}.json'
                if path.exists():continue
                res=run(*inputs,group,side,n)
                path.write_text(json.dumps(res))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('groups',nargs='+')
    p.add_argument('--circles',action='store_true')
    p.add_argument('--old',action='store_true')
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--sides',nargs='+',type=int,default=[20,10])
    k=p.parse_args()
    main(k.groups,k.circles,k.old,k.first,k.count,k.sides)

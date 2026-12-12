"""Infer candidate Fugro NW file numbers. Treat range direction as unknown."""
from itertools import combinations
import csv, json
import numpy as np
from scipy.optimize import linprog
from contacts import contacts, pos, SITES, ROOT
from grid import RESULTS
NUMBERS=np.arange(1,41,dtype=int)

def points(sign=1):
    # Exclude infill 01NW_500mNW and 11NWa_xtf, count normal line tokens alone.
    return [dict(id=f['id'],contact=f['CONTACT_RE'],block=f['sourceblock'],number=abs(f['line']),
                 offset=sign*pos(f['lonlat']),distance=f['RANGE_CONT'],height=f['FISH_HEIGH'],
                 lon=f['lonlat'][0],lat=f['lonlat'][1])
            for f in contacts() if 'line' in f and f['line']*sign>0 and not f['extra']]
def write(name,rows):
    with (RESULTS/(name+'.csv')).open('w') as fp:
        writer=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def envelope(pts,extra=150,step=(1600,1800),constant=False,slant=False):
    n,q,d,h=np.array([[r[k] for r in pts] for k in ['number','offset','distance','height']])
    if slant:d=np.sqrt(np.maximum(d*d-h*h,0))
    radius=d+extra
    if constant:
        # A single unknown slope shared across all steps. Intersect every pair
        # of bounds at each candidate slope. All breakpoints are pairwise crosses.
        dn=n[:,None]-n[None,:]
        a,b=q-radius,q+radius
        def crossings(v,w):
            return ((v[:,None]-w[None,:])[dn!=0]/dn[dn!=0])
        steps=np.r_[step,crossings(a,a),crossings(b,b),crossings(a,b)]
        steps=steps[(steps>=step[0])&(steps<=step[1])]
        lo=(a[None,:]-steps[:,None]*n).max(axis=1)
        hi=(b[None,:]-steps[:,None]*n).min(axis=1)
        ok=lo<=hi+1e-7
        if not np.any(ok):return None
        mat=NUMBERS[:,None]*steps[ok]
        return np.min(mat+lo[ok],axis=1),np.max(mat+hi[ok],axis=1)
    delta=NUMBERS[:,None]-n
    lo=np.max(q-radius+np.minimum(step[0]*delta,step[1]*delta),axis=1)
    hi=np.min(q+radius+np.maximum(step[0]*delta,step[1]*delta),axis=1)
    return (lo,hi) if np.all(lo<=hi+1e-7) else None

def lp_check(pts,e,extra=150):
    # Independent verification using one variable per numbered line.
    dn=np.diff(np.eye(len(NUMBERS)),axis=0)
    obs=np.eye(len(NUMBERS))[[r['number']-1 for r in pts]]
    q=np.array([r['offset'] for r in pts])
    w=np.array([r['distance'] for r in pts])+extra
    A=np.vstack((dn,-dn,obs,-obs))
    b=np.r_[np.ones(len(dn))*1800,np.ones(len(dn))*(-1600),q+w,-q+w]
    for i in range(20,23):
        for j,sign in enumerate([1,-1]):
            sol=linprog(np.eye(len(NUMBERS))[i]*sign,A,b,bounds=(None,None))
            assert sol.success and abs(sign*sol.fun-e[j][i])<1e-6

def nearest(e,q):
    # A line is possible if there is a permitted realization where it is
    # nearer to q than any other. Compare with the two adjacent midpoints.
    # The lower and upper profiles are themselves feasible, all convex
    # combinations are feasible too, and line order is strict.
    a,b=e
    return NUMBERS[(np.r_[-np.inf,(a[1:]+a[:-1])/2]<=q)&(np.r_[(b[1:]+b[:-1])/2,np.inf]>=q)]
def encode(values):return ' '.join(str(k) for k in values)
def recover(e,r,extra):
    a,b=e
    rad=r['distance']+extra
    return NUMBERS[(a<=r['offset']+rad)&(b>=r['offset']-rad)]

def run():
    target=pos(SITES[7])
    print('Signed offset of R4 south',target)
    nw=points(1)
    se=points(-1)
    write('line_contacts',[dict(direction=d,**p)for d,pts in [('NW',nw),('SE',se)]for p in pts])
    lp_check(nw,envelope(nw))
    lp_check(se,envelope(se))
    hold=[]
    for name,pts in [('NW',nw),('SE',se)]:
        for const in [False,True]:
            for extra in [150,300,500]:
                for i,r in enumerate(pts):
                    e=envelope(pts[:i]+pts[i+1:],extra,constant=const)
                    if e is None:raise ValueError('infeasible training data')
                    labels=recover(e,r,extra)
                    row=dict(direction=name,constant=int(const),extra=extra,held_out=r['contact'],
                             true=r['number'],possible=encode(labels),included=int(r['number'] in labels),unique=int(len(labels)==1))
                    hold.append(row)
    write('line_holdout',hold)
    rows=[]
    def record(tag,pts=nw,**args):
        e=envelope(pts,**args)
        row=dict(model=tag,possible=encode(nearest(e,target)) if e else 'infeasible')
        for n in [21,22,23]:
            for k,side in enumerate(['lo','hi']):row[f'n{n}_{side}']=round(e[k][n-1],2) if e else ''
        rows.append(row)
    for const in [False,True]:
        for extra in [100,150,250,300,500,750]:
            record(('linear' if const else 'variable')+'_'+str(extra),extra=extra,constant=const)
    record('slant_range',slant=True)
    record('1600_to_2000',step=(1600,2000))
    record('1500_to_2000',step=(1500,2000))
    record('fixed1700',step=(1700,1700))
    for i,j in combinations(range(len(nw)),2):
        record('omit_%s_%s'%(nw[i]['id'],nw[j]['id']),[r for k,r in enumerate(nw) if k not in (i,j)])
    for i,r in enumerate(nw):
        record('omit_'+str(r['id']),nw[:i]+nw[i+1:])
    for b in sorted({p['block'] for p in nw}):
        record('omit_'+b,[p for p in nw if p['block']!=b])
    write('line_sensitivity',rows)
    for row in rows[:16]:print(*row.values())
    for side in ['NW','SE']:
        for c in [0,1]:
            a=[r for r in hold if r['direction']==side and r['extra']==150 and r['constant']==c]
            print(side,c,len(a),sum(r['included'] for r in a),sum(r['unique'] for r in a))
    print('ambiguous removals',[(r['model'],r['possible'])for r in rows[16:] if r['possible']!='22'])
if __name__=='__main__': run()

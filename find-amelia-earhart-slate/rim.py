"""How much does the chart disagreement *inside* the R385 box change?

The experiment only changes a survey assumption. It does not use a
putative bearing and supplies no evidence for a specific flight path.
"""
import argparse,csv
import numpy as np
from chart_scale import Chart,ROOT,layers,transfer,LO,H,ROT,CENTRE,A,affine,pixelmask,sweep
from focus import SHAPE
from olive_core import X_EDGES,Y_EDGES

# Centres in the WGS84 frame of R381. The flight maps being ranked
# retain Slate's local coordinates for consistency with SCALE.
PATCHES={'R385':(79,-11,5),'R389':(75,-11,5),'NW84':(84,-12,10),'NW83':(83,-13,10),
         'rim':(79,-11,15),'north':(80,-10,35)}

def area_masks(chart,covered,res,geo=False):
    x,y=np.meshgrid(X_EDGES[:-1]+1,Y_EDGES[:-1]+1)
    use=(abs(x)<139)&(abs(y)<124)
    assert not np.any(chart.cover[~use])
    orig=np.stack([x[use],y[use]],1)
    offset=(np.arange(res)+.5)*2/res-1.
    totals={k:np.zeros(len(orig)) for k in ['islands','texture',*PATCHES]}
    stats={k:np.zeros(5) for k in PATCHES}
    for a in offset:
        pts=np.concatenate([orig+[a,b] for b in offset])
        newxy=affine(*(H-[360.,0.]+pts/60.).T)
        new=pixelmask(chart.gray,newxy)
        sb=(newxy-CENTRE)@np.linalg.inv(A).T
        old=chart.mask(*(sb@ROT if geo else pts).T)
        def accumulate(k,q):
            totals[k]+=q.reshape(res,-1).sum(0)
        accumulate('islands',old);accumulate('texture',new)
        for k,(s,b,r) in PATCHES.items():
            inside=(np.abs(sb-[s,b])<r).all(1)
            q=old[inside];t=new[inside]
            stats[k]+=np.array([inside.sum(),q.sum(),t.sum(),(q&~t).sum(),(t&~q).sum()])
            accumulate(k,np.where(inside,new,old))
    stats={k:v*4/res**2 for k,v in stats.items()}
    def filled(v):
        g=np.zeros_like(covered)
        g[use]=v/res**2
        return g
    if res==5 and not geo:np.testing.assert_allclose(filled(totals['islands']),chart.cover,atol=1.e-8)
    maps={k:filled(v) for k,v in totals.items()}
    for k in PATCHES:
        plus=maps[k]-maps['islands']
        np.testing.assert_allclose(plus.sum()*4,stats[k][4]-stats[k][3],atol=1.e-8)
        maps['except'+k]=maps['texture']-plus
    return maps,stats

def solve(res,chart,T,prior,base,covered,geo):
    gray,stats=area_masks(chart,covered,res,geo)
    rows=[]
    s,b=np.indices(tuple(np.array(SHAPE)-19)).transpose(1,2,0).reshape(-1,2).T+(LO+10)[:,None]
    east=(s<=30)&(s>=-20)&(b>=10)
    north=(s>=60)&(b<=5)
    # Compare the maxima on either side rather than one fixed east square.
    def peak(v,m=True):
        ix=np.where(m,v,-np.inf).argmax()
        return [s[ix],b[ix],v[ix]]
    for credit in [.5,.9,1.]:
        for k,g in gray.items():
            det=np.minimum(1.,base+credit*np.maximum(g-covered,0.))
            raw=prior*(1.-det)
            m=(T@raw.ravel()).reshape(SHAPE)/4.
            v=sweep(m,10)[2].ravel()/raw.sum()
            p=peak(v);e=peak(v,east);n=peak(v,north)
            if k=='islands':
                start=v*raw.sum();assert start.max()>0
            # If the best square moves from east to north, compute
            # the fraction of the detection change needed for a tie.
            # Interpolate unnormalized masses. Restrict the monotone
            # threshold test to the northern patches only.
            share=''
            if k in PATCHES:
                change=v*raw.sum()-start
                assert np.abs(change[east]).max()<1.e-10
                gains=north&(change>1.e-10)
                if np.any(gains):
                    cut=((start[east].max()-start[gains])/change[gains]).min()
                    if 0<=cut<=1:
                        tie=start+cut*change
                        np.testing.assert_allclose(tie[east].max(),tie[north].max(),atol=1.e-9)
                        share=cut
            if res==10 and not geo and credit==.9 and k in ('islands','texture'):
                assert tuple(p[:2])==((15,22) if k=='islands' else (83,-13))
            c=np.pad(m,((1,0),(1,0))).cumsum(0).cumsum(1)
            long=(c[40:,10:]+c[:-40,:-10]-c[40:,:-10]-c[:-40,10:])/raw.sum()
            si,bi=LO+[20,5]+np.unravel_index(long.argmax(),long.shape)
            row=[int(geo),res,credit,k,*stats.get(k.removeprefix('except'),['']*5),*p,*e,*n,n[-1]-e[-1],share,si,bi,long.max()]
            rows.append(row)
            if credit==.9:
                print(res,k,'switch area',np.round(stats[k][3],3) if k in PATCHES else '-',
                    'winner',p[:2],'E,N,gap pp',np.round(100*np.array([e[-1],n[-1],n[-1]-e[-1]]),4),
                    'threshold',share,flush=True)
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
    z,l=layers();chart=Chart();T=transfer(1)
    with np.load(ROOT/'waitt_lines.npz') as f:covered=f['data'].astype(float)
    table=[]
    for res in [5,10,20]:
        for geo in (False,True):table.extend(solve(res,chart,T,z,l['rest0'],covered,geo))
    with open(a.out+'.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('geo res credit change boxArea oldGray newGray oldOnly newOnly s b peak sEast bEast peakEast sNorth bNorth peakNorth difference fraction sLong bLong peakLong'.split())
        w.writerows(table)

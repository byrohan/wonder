"""Test association with a distinct AUV display, matched on location and topography."""
from .horizon import gc,dem,D,R,ANGLES
import numpy as np,pandas as pd
from scipy.ndimage import maximum_filter,minimum_filter
def load():
    ij=np.load(D/'centres.npy',mmap_mode='r')
    mask=np.load(D/'layer.npy',mmap_mode='r')[ij[:,0],ij[:,1]]
    views={k:np.load(D/f'views{k}.npy',mmap_mode='r')for k in ANGLES}
    return ij,mask,views
def topo(ij):
    z=dem();rows=gc();a,b=ij.T
    dx=rows[a,1];dy=rows[a,2]
    gz=np.hypot((z[a,b+1]-z[a,b-1])/(2*dx),(z[a+1,b]-z[a-1,b])/(2*dy))
    angle=np.degrees(np.arctan(gz))
    high=np.full(len(a),-np.inf);low=-high
    # 8 directions for local relief, extending roughly half a kilometre.
    for r,c in [(0,0),(3,3),(3,-3),(-3,3),(-3,-3),(0,4),(0,-4),(4,0),(-4,0)]:
        x=z[a+r,b+c]
        high=np.maximum(high,x);low=np.minimum(low,x)
    return angle,high-low
def match(group,is_high,auv):
    # Standardize control AUV fraction to the high-obstruction sample within common support.
    inv=np.unique(group,return_inverse=True)[1]
    x=inv[is_high];y=inv[~is_high]
    n=int(inv.max())+1;hi=np.bincount(x,minlength=n);lo=np.bincount(y,minlength=n)
    hit=np.bincount(x,weights=auv[is_high],minlength=n)
    other=np.bincount(y,weights=auv[~is_high],minlength=n)
    ok=(hi>=1)&(lo>=5)
    q=hi[ok];case=hit[ok].sum()/q.sum()
    ctrl=np.average(other[ok]/lo[ok],weights=q)
    dif=(hit[ok]/q-other[ok]/lo[ok])
    return dict(n_high=int(hi.sum()),n_used=int(q.sum()),strata=int(ok.sum()),high_pct=case*100,
                matched_base_pct=ctrl*100,diff_points=(case-ctrl)*100,ratio=case/ctrl,
                strata_pos=int((dif>0).sum()),strata_neg=int((dif<0).sum()))
def run():
    ij,m,a=load()
    p=gc()
    records=[];st=[]
    for k,name in [(1,'tow'),(2,'gp'),(4,'dhj')]:
        keep=np.isin(m,[k,k+8])
        for v in a.values():keep&=v[:,0]!=255
        sel=np.flatnonzero(keep);ang,rel=topo(ij[sel])
        ok=np.isfinite(ang+rel)
        sel=sel[ok];ang=ang[ok];rel=rel[ok]
        y,x=ij[sel].T
        auv=(m[sel]&8)>0
        sector=np.floor(-p[y,0]).astype(np.int32)
        for head in ANGLES:
            v=a[head][sel,2]
            for cutoff in (1,10,20,40):
                hard=v>=cutoff
                for s in [0,*np.unique(sector)]:
                    h=hard if not s else hard&(sector==s)
                    l=~hard if not s else ~hard&(sector==s)
                    if h.sum()<10:continue
                    st.append(dict(sensor=name,angle=head,cutoff=cutoff,lat_band_south=s,high=int(h.sum()),high_auv=int(auv[h].sum()),other=int(l.sum()),other_auv=int(auv[l].sum()),high_pct=auv[h].mean()*100,other_pct=auv[l].mean()*100))
            # Local matching, thresholds in phase counts. Same bins for every angle.
            if name=='dhj':continue
            slopegrp=np.digitize(ang,[1,2,3,4,5,7,9,12,15,20,25,30,35,40])
            reliefgrp=np.digitize(rel,[10,25,50,75,100,150,200,250,300,400,500,700,1000])
            for size in (40,160):
                g=(y//size)*1000+(x//size)
                for method,code in [('position',g),('with_slope',g*20+slopegrp),('with_slope_relief',(g*20+slopegrp)*20+reliefgrp)]:
                    for cutoff in [10,20]:
                        if (v>=cutoff).sum()<100:continue
                        rec=match(code,v>=cutoff,auv)
                        records.append(dict(sensor=name,angle=head,box_cells=size,strata_type=method,cutoff=cutoff,**rec))
    u=pd.DataFrame(records)
    u.to_csv(R/'matched.csv',index=False,float_format='%.6f')
    w=pd.DataFrame(st)
    w.to_csv(R/'association.csv',index=False,float_format='%.6f')
    print(w[(w.lat_band_south==0)&(w.angle==0)].round(2).to_string(index=False))
    print(u[(u.cutoff==10)&(u.box_cells==40)].round(2).to_string(index=False))
if __name__=='__main__':run()

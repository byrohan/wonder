"""Test the timing of an especially short dip against instrument-cadence alternatives."""
from physical import *
from scipy.optimize import differential_evolution

def compare(k,field='sap'):
    seed=lead(k)
    p0,e0,d0=[seed[x] for x in ('period','epoch','duration')]
    with np.load(D/'quarter'/f'{k}.npz') as h:
        t=h['time'];q=h['q'];cad=h['cad'].astype(float)
        y=h[field].astype(float)
        keep=(h['quality']==0)&np.isfinite(y)&mask(k,t)&(q>0)
        n=np.rint((t-e0)/p0).astype(int)
        delta=t-e0-p0*n
        keep&=abs(delta)<max(.16,3*d0)
        # Convert actual time to cadence coordinates relative to cycle zero.
        clock=(cad-np.interp(e0,t,cad))*CAD
        dev=clock-n*p0
    valid=[]
    for j in np.unique(n[keep]):
        ii=(n==j)&keep
        if (abs(delta[ii])<d0*.6).sum()<1:continue
        if min((delta[ii]<-d0).sum(),(delta[ii]>d0).sum())<3:continue
        yy=y[ii]
        med=np.median(yy);yy=1.e6*(yy/med-1.)
        baseline=abs(delta[ii])>d0
        diff=yy-np.polyval(np.polyfit(delta[ii][baseline],yy[baseline],1),delta[ii])
        valid.append(np.column_stack([delta[ii],dev[ii],yy,np.full(ii.sum(),j),np.full(ii.sum(),mad(diff[baseline]))]))
    dt,dc,y,ns,sig=np.vstack(valid).T
    ids=np.unique(ns,return_inverse=True)[1]
    def add(x):return np.bincount(ids,weights=x)
    size=add(np.ones(len(y)))
    x=dt-(add(dt)/size)[ids]
    norm=add(x*x)
    def project(v):return v-(add(v)/size)[ids]-x*(add(v*x)/norm)[ids]
    std=np.median(sig)
    w=1./np.clip(sig,std*.85,std*1.75)**2
    y=project(y)
    w/=np.mean(w*y*y)
    def result(par,mode):
        shift,drift,dur=par
        r=(dt if mode=='sky' else dc)-shift-drift*ns
        # analytic exposure integration of a box
        a=np.maximum(0,np.minimum(r+CAD/2,dur/2)-np.maximum(r-CAD/2,-dur/2))/CAD
        a=project(a)
        num=-(a*w)@y;den=(w*a)@a
        return max(0.,num)**2/max(den,1.e-30),num/max(den,1.e-30)
    out=[]
    for mode in ['sky','cadence','integer']:
        fixed=round(p0/CAD)*CAD-p0
        if mode=='integer' and abs(fixed)*np.max(abs(ns))>d0*1.3:continue
        bounds=[(-.75*d0,.75*d0),(-d0/np.max(abs(ns)),d0/np.max(abs(ns))) if mode!='integer' else (fixed,fixed),(.25*d0,1.45*d0)]
        obj=lambda u:-result(u,mode)[0]
        best=differential_evolution(obj,bounds,tol=2.e-5,seed=423,polish=False,popsize=9)
        epoch,drift,dur=best.x
        power,depth=result(best.x,mode)
        out.append([mode,len(valid),round(p0+drift,9),round(dur*24,3),round(depth,2),round(power,1)])
    return out
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='+',type=int)
    for k in ap.parse_args().ids:
        for field in ('sap','pdc'):print(k,field,compare(k,field),flush=True)

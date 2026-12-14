"""Check fixed transit predictions in quarterly SAP, PDC and centroid time series."""
from transit import *
from quarters import retrieve

def predictions(k,idx,folder='blind'):
    return json.loads((D/folder/f'{k}.json').read_text())[idx]

def inputs(k,c,skip=0,scale=1.,strict=True):
    retrieve(k)
    with np.load(D/'quarter'/f'{k}.npz') as h:
        t=h['time'];q=h['q'];y=h[c].astype(float)
        valid=mask(k,t,skip,scale)&np.isfinite(y)&(q>=1)
        if strict:valid&=h['quality']==0
        else:valid&=(h['quality']&1130799)==0
    for i in np.unique(q):
        use=(q==i)&valid
        if not use.any():continue
        if c in ('sap','pdc'):y[use]=(y[use]/np.median(y[use])-1)*1e6
        else:y[use]=(y[use]-np.median(y[use]))*1e3
    return t[valid],y[valid],q[valid]

def contrasts(data,d,centers,outer=2.0):
    # Difference between in-transit average and a line joining sideband means.
    t,y,q=data
    limits=np.array([-outer,-.72,-.5,.5,.72,outer])*d
    a,b,c,e,f,g=np.searchsorted(t,centers[None,:]+limits[:,None])
    def means(x):
        cs=np.r_[0.,np.cumsum(x)]
        return [(cs[j]-cs[i])/np.maximum(1,j-i) for i,j in [(a,b),(c,e),(f,g)]]
    l,m,r=means(t)
    ly,my,ry=means(y)
    good=((b-a)>=max(1,.40*d/CAD))&((g-f)>=max(1,.40*d/CAD))&((e-c)>=max(1,.55*d/CAD))
    i=q[np.clip(c,0,len(t)-1)]
    good&=q[np.clip(a,0,len(t)-1)]==q[np.clip(g-1,0,len(t)-1)]
    out=ly+(ry-ly)*(m-l)/np.maximum(r-l,1.e-6)-my
    return np.where(good,out,np.nan),i

def evaluate(data,trial,outer=2.,nshift=511):
    p,e,d=[trial[k] for k in ('period','epoch','duration')]
    t,y,q=data
    grid,quarters=contrasts(data,d,t,outer)
    qi=np.zeros(18)
    for i in np.unique(q):
        jj=(quarters==i)&np.isfinite(grid)
        if jj.sum()>=50:qi[i]=mad(grid[jj])
    n=np.arange(np.floor((t[0]-e)/p)-1,np.ceil((t[-1]-e)/p)+1).astype(int)
    shifts=np.linspace(0,p,nshift+1) if nshift else np.zeros(1)
    if nshift:shifts=shifts[:-1]
    centers=e+n*p
    times=centers[:,None]+shifts[None,:]
    dep,qs=contrasts(data,d,times.ravel(),outer)
    scale=qi[qs]
    ok=(scale>0)&np.isfinite(dep)&(abs(dep)<6*scale)
    w=np.zeros(len(dep));w[ok]=scale[ok]**-2
    w=w.reshape(times.shape);dep=dep.reshape(times.shape);qs=qs.reshape(times.shape)
    a=np.nan_to_num(dep)*w
    scores=a.sum(axis=0)/np.sqrt(np.maximum(w.sum(axis=0),1.e-30))
    off=(abs(phase(shifts,p,0))>min(p/4,2.8*d))&(w.sum(axis=0)>0)
    scatter=mad(scores[off]) if off.sum()>10 else 1.
    def stats(ids):
        use=ids&(w[:,0]>0)
        ww=w[use,0];aa=a[use,0]
        if not use.any():return [0]*5
        depth=aa.sum()/ww.sum()
        std=np.sqrt(max(ww.sum(),np.sum((aa-ww*depth)**2)))/ww.sum()
        return [round(depth,4),round(std,4),round(depth/std,3),int((aa>0).sum()),len(aa)]
    val=blocks(centers)[1]
    result=dict(all=stats(n==n),train=stats(~val),test=stats(val),odd=stats(n%2==1),even=stats(n%2==0),
              null_sigma=round(scatter,3),shift_z=round(scores[0]/scatter,3) if scatter>.05 and off.sum()>10 else None,
              higher_shifts=int((scores[off]>=scores[0]).sum()),N_shift=int(off.sum()))
    if nshift:result['secondary_z']=round(scores[len(scores)//2],3)
    return result,np.column_stack((centers,n,qs[:,0],dep[:,0],w[:,0]))

def review(k,idx,folder='blind',detail=False):
    trial=predictions(k,idx,folder)
    print('KIC',k,'period',trial['period'],'BKJD',trial['epoch'],'duration h',round(trial['duration']*24,3))
    skip=trial['period'] if folder=='control' else 0
    out={}
    for c in ('sap','pdc','x','y'):
        data=inputs(k,c,skip)
        row,events=evaluate(data,trial)
        print(c,row if detail else (row['all'],row['test'][2],row['shift_z'],row['higher_shifts'],row['secondary_z']))
        out[c]=row
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='+',help='KIC:index with index starting at 0')
    ap.add_argument('--folder',default='blind')
    ap.add_argument('--detail',action='store_true')
    args=ap.parse_args()
    for code in args.ids:
        k,i=map(int,code.split(':'))
        review(k,i,args.folder,args.detail)

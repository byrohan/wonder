"""Does the public GP display change where the terrain predicts blocked views?
Compare the plan against translated parallel-line grids. No echo labels are inferred.
"""
from .zgrid import grid,U,V,ll,pix,D,R
from .terrain_grid import dem
from .gp_trials import z2
from scipy.ndimage import map_coordinates
import numpy as np,pandas as pd
import json
# 50 m grid. Lookup elevations every 10 m with a halo for range checks.
# Coordinates in the chart projection for this independent check.
def tests():
    p=D/'shade.npz'
    if p.exists():return dict(np.load(p))
    z=dem();image=grid()
    u=np.arange(1,len(U),2)
    j=np.arange(162,len(V)-160,5)
    # Approximate local brightness and variability over 50 m (2 x 5 pixels).
    def metrics(ix):
        a=np.stack([image[ix[:,None]+i,j[None,:]+s] for i in [-1,0]for s in range(-2,3)]).astype('f')
        ok=a>0
        return ok.sum(0),np.median(a,axis=0),a.std(axis=0)
    out=[]
    for n in range(0,len(u),120):
        ix=u[n:n+120]
        x,y=ll(U[ix,None],V[None,:])
        r,c=pix(x,y)
        dep=map_coordinates(z,[r,c],order=1,mode='constant',cval=np.nan,prefilter=False)
        count,tone,std=metrics(ix)
        pos=dep[:,j]
        slopes=(dep[:,j+6]-dep[:,j-6])/120.
        grad=(dep[np.minimum(np.arange(len(ix))+1,len(ix)-1)[:,None],j]-dep[np.maximum(np.arange(len(ix))-1,0)[:,None],j])/100.
        mat=dict(count=count,tone=tone,std=std,slope=slopes,strike=grad)
        # For each side compute slope to highest obstruction as range increases, then
        # find required sonar altitude at each candidate nearest line. Index fixed across U.
        for shift in range(-700,801,100):mat['s%d'%shift]=np.full(pos.shape,1e6,dtype='f')
        for s in [-1,1]:
            rise=np.full(pos.shape,-1e6,dtype='f')
            for k in range(1,101):
                p1=dep[:,j+s*k]
                rise=np.maximum(rise,(p1-pos-1.)/(10*k))
                if k%5!=2 and k%5!=3:continue
                dest=V[j+s*k]
                # Treat the two grid points 5 m away from the line using the inner one.
                kk=(dest+s*5).astype(int)
                for shift in range(-700,801,100):
                    active=(kk-shift)%1600==0
                    if active.any():
                        key='s%d'%shift
                        mat[key][:,active]=np.minimum(mat[key][:,active],
                            rise[:,active]*(10*k)+pos[:,active]+1.-p1[:,active])
        out.append(mat)
    whole={key:np.vstack([a[key]for a in out])for key in out[0]}
    whole.update(u=U[u],v=V[j])
    np.savez(p,**whole)
    return whole

def run():
    z=tests()
    # All 10 display samples present. Away from line centres. Same area for all shifts.
    base=(z['count']==10)&np.isfinite(z['slope'])&np.isfinite(z['strike'])
    for k in range(-700,801,100):base&=np.isfinite(z['s%d'%k])&(z['s%d'%k]<1.e5)
    base&=(abs((z['v'][None,:]+800)%1600-800)>=200)
    i,j=np.where(base)
    print('valid',len(i))
    y=z['tone'][i,j];s=z['std'][i,j]
    slope=z['slope'][i,j];strike=z['strike'][i,j]
    u=z['u'][i];v=z['v'][j]
    rows=[]
    # Compare obstructed samples with others in same 10 km interval and same cross-line column.
    # Then group also by absolute cross and along slope to better separate rough topography.
    block=(i//200)*len(z['v'])+j
    p=np.minimum(8,np.floor(abs(slope)/.05)).astype(int)
    q=np.minimum(4,np.floor(abs(strike)/.08)).astype(int)
    for label,key in [('location',block),('roughness',block*45+p*5+q),('signed',90*block+(p*5+q)*2+(slope>0))]:
        key=pd.factorize(key)[0]
        n=np.bincount(key)
        sums=[np.bincount(key,weights=r)for r in [y,s]]
        for shift in range(-700,801,100):
            req=z['s%d'%shift][i,j]
            for alt in [150,200]:
                a=req>alt
                ka=key[a]
                count=np.bincount(ka,minlength=len(n));rest=n-count
                good=rest[ka]>=5
                res=dict(match=label,shift_m=shift,altitude=alt,obstructed=a.sum(),matched=good.sum())
                for name,f,total in zip(['tone','spread'],[y,s],sums):
                    avg=(total-np.bincount(ka,weights=f[a],minlength=len(n)))/np.maximum(rest,1)
                    val=f[a][good]
                    diff=val-avg[ka][good]
                    res[name]=val.mean();res[name+'_delta']=diff.mean()
                    res[name+'_lower']=(diff<0).mean()
                    for b in [0,1]:
                        sel=((u[a][good]//20000)%2)==b
                        res[name+'_delta'+str(b)]=diff[sel].mean()
                rows.append(res)
    df=pd.DataFrame(rows)
    df.to_csv(R/'shading.csv',index=False,float_format='%.5f')
    print(df[(df.altitude==150)&(df.match=='location')][['shift_m','obstructed','matched','tone_delta','tone_lower','spread_delta']].round(3).to_string(index=False))
    print(df[(df.shift_m.isin([0,800]))].round(3).to_string(index=False))
if __name__=='__main__':run()

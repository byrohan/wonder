"""Audit native 4 by 4 constant blocks and check historical chart backdrops."""
from phoenix import *
from grid import open_all,take
from rasterio.windows import Window
def count(ds,models):
    locs=[]
    for r in range(0,ds.height//4*4,1024):
        data=ds.read(1,window=Window(0,r,ds.width//4*4,min(1024,ds.height//4*4-r)))
        a=data.reshape(data.shape[0]//4,4,data.shape[1]//4,4)
        v=a[:,0,:,0]
        same=v>0
        for i in range(4):
            for j in range(4):
                if i+j:same&=a[:,i,:,j]==v
        yy,xx=np.where(same)
        if not len(xx):continue
        lon,lat=ds.transform*(4*xx+2,r+4*yy+2)
        locs.append(np.c_[*P.transform(lon,lat),v[same]])
    a=np.vstack(locs)
    rows=[]
    for ln,(pt,ne,nw) in models.items():
        off=(a[:,:2]-pt)@nw
        for field,use in [('243',a[:,2]==243),('other',a[:,2]!=243)]:
            for tol in [200,500,800,1000,1200]:
                rows.append(dict(line=ln,kind=field,tolerance=tol,total=use.sum(),within=(use&(abs(off)<=tol)).sum()))
                if tol==1000:print(rows[-1],flush=True)
    export('phoenix_blocks',rows)
    return a
def backdrops(ds,model):
    origin,ne,nw=model
    rows=[]
    for pn,img in panels():
        tr,lines,res=fit(pn,img)
        # Restrict to desaturated interior where sonar is actually depicted.
        r,g,b=img.transpose(2,0,1)
        mono=(img.max(axis=2)-img.min(axis=2)<12)&(r>12)&(r<225)
        mono[:20]=mono[-20:]=False
        mono[:,:20]=mono[:,-20:]=False
        y,x=np.where(mono)
        xy=np.c_[x,y,np.ones(len(x))]@tr
        q=(xy-origin)@nw
        s=(xy-origin)@ne
        u,v=BACK.transform(*xy.T)
        z=take(ds,u,v)
        raw=img[y,x].mean(axis=1)
        for j in range(-2000,2000,100):
            h=(q>=j)&(q<j+100)
            if h.sum()<50:continue
            zz=z[h];rr=raw[h]
            rows.append(dict(page=pn,from_nw_m=j,along_km=round(s[h].mean()/1000,2),monochrome=len(zz),
                mean_old=round(rr.mean(),3),sd_old=round(rr.std(),3),new_zero=(zz==0).sum(),new_243=(zz==243).sum(),
                mean_new=round(zz.mean(),3),sd_new=round(zz.std(),3)))
    export('phoenix_backdrops',rows)
    import pandas as pd
    df=pd.DataFrame(rows)
    print(df.loc[(df.from_nw_m>=-1000)&(df.from_nw_m<1000)].groupby('page')[['monochrome','new_zero','new_243']].sum())
if __name__=='__main__':
    models=recover()
    ds=open_all()['gp']
    backdrops(ds,models[6])
    count(ds,models)

"""Generate terrain hypotheses before looking at higher-cost simulated debris fields."""
from .calibrate import load
from .terrain_grid import D,R,gc,geo,dem,NR,NC
import numpy as np, pandas as pd,shapely as sh
from scipy.spatial import cKDTree
from grid import GEOD,local
from corridor import chart
from contacts import arc,contacts
from survey_arc import ga,closest
from shiplegs import segments
from blocks import polygons
def pool():
    ij,m,a=load()
    rows=gc()
    v=a[0];ok=(m==1)|(m==2)|(m==4)
    for q in a.values():ok &= q[:,0]!=255
    # Consider elevations on which any reference view (or the perpendicular
    # alternative) is blocked in at least 1/85 phases. Find 200 m radius context.
    choose=ok&((v[:,2]>=1)|(a[90][:,2]>=1))
    sel=np.flatnonzero(choose)
    y,x=ij[sel].T
    print('starting valid',ok.sum(), 'seeds',len(y),flush=True)
    # Lookup index with -1 guard for cropped/missing positions.
    table=np.full((NR,NC),-1,np.int32);table[ij[:,0],ij[:,1]]=np.arange(len(ij),dtype=np.int32)
    n=len(y); accum=np.zeros((n,10),float)
    denom=np.zeros(n);common=np.zeros(n);same=np.zeros(n)
    for di in range(-2,3):
        for dj in range(-2,3):
            s=table[y+di,x+dj]
            wt=(np.hypot(rows[y,1]*dj,rows[y,2]*di)<=200).astype(float)
            denom+=wt
            valid=(s>=0)
            for arr in a.values():valid &= arr[s,0]!=255
            h=wt*valid;common+=h
            same+=h*(m[s]==m[sel])
            accum+=h[:,None]*np.c_[v[s,2],a[-15][s,2],a[15][s,2],a[90][s,2],
                            v[s,3],v[s,5],v[s,8]*85./80,v[s,9]*85./90,v[s,6],v[s,0]]
    u=accum/denom[:,None]/85
    # Require full terrain support and only one public product at all centres in this disk.
    mask=(same==denom)&(common==denom)
    names='main left right transverse high tall dense sparse slant low'.split()
    data=pd.DataFrame(u[mask],columns=names)
    s=sel[mask];y,x=ij[s].T
    data['row']=y;data['col']=x;data['layer']=m[s]
    data['lon'],data['lat']=geo(y,x)
    data['ga_est']=(rows[y,4]-x)*rows[y,1]*np.cos(rows[y,3])/1852
    data['ref_est']=(rows[y,5]-x)*rows[y,1]*np.cos(rows[y,3])/1852
    data['robust']=data[['left','right','main','high','tall','dense']].min(axis=1)
    data['spread']=data[['left','right','main']].mean(axis=1)
    data['all_views']=data[['main','transverse']].min(axis=1)
    data['swing']=data.spread-data.transverse
    data['depth']=-dem()[y,x]
    data.to_csv(D/'seed_table.csv',index=False,float_format='%.8f')
    print('full seeds',data.shape,flush=True)
    return data
def select(t):
    # Build separated hypotheses under multiple controls, not posterior odds.
    q=t[(t.ga_est.abs()<25)&(t.ref_est.abs()<25)].copy()
    q['band']=np.floor(-q.lat).astype(int)
    print(q.groupby('band')[['main','robust','all_views','swing']].max().round(3).to_string())
    picks={}
    for tag,subset,metric,n in [
        ('tow',q[q.layer==1],'robust',45),
        ('gp',q[q.layer==2],'robust',16),
        ('dhj',q[q.layer==4],'robust',5),
        ('swing',q,'swing',20),('bowl',q,'all_views',20),
        ('close',q[(q.ga_est.abs()<10)&(q.ref_est.abs()<10)],'robust',18),
        *[(f'band{i}',q[q.band==i],'robust',6)for i in range(32,40)]]:
        keep=[]
        for idx,r in subset.nlargest(3000,metric).iterrows():
            if r[metric]<=0:break
            if any(np.hypot(r.row-a,r.col-b)<21 for a,b in keep):continue
            picks.setdefault(idx,[]).append(tag);keep.append((r.row,r.col))
            if len(keep)==n:break
    z=q.loc[list(picks)].copy()
    z['category']=['+'.join(picks[i]) for i in z.index]
    z=z.sort_values('robust',ascending=False)
    z['key']=['H%03d'%i for i in range(1,len(z)+1)]
    return z
def context(z):
    ch=chart();tracks=list(segments())
    a,b=ga(),arc();cc=list(contacts());out=[]
    for r in z.itertuples():
        lon,lat=r.lon,r.lat
        fn=local(lon,lat).transform;zero=sh.Point(0,0)
        t=sh.transform(ch,fn,interleaved=False)
        trace=t.boundary.distance(zero)*(-1 if t.contains(zero) else 1)
        block=next((k for k,g in polygons(fn).items() if g.contains(zero)),'outer')
        cmin=min(GEOD.inv(lon,lat,*v['lonlat'])[2] for v in cc)
        best=(1e9,'','')
        for trip,times,xy,h,kn,ok in tracks:
            pts=np.column_stack(fn(*xy.T));ls=sh.linestrings(np.stack([pts[:-1],pts[1:]],axis=1))
            dist=np.where(ok,sh.distance(zero,ls),np.inf)
            j=np.argmin(dist)
            if best[0]>dist[j]:best=(dist[j],trip,str(times[j]))
        out.append(dict(ga_nm=closest(a,(lon,lat))/1852,ref_nm=closest(b,(lon,lat))/1852,block=block,oi18_km=trace/1e3,
                    contact_km=cmin/1e3,ship_km=best[0]/1e3,ship=best[1],ship_start_utc=best[2]))
    out=pd.concat([z.reset_index(drop=True),pd.DataFrame(out)],axis=1)
    return out
if __name__=='__main__':
    t=pool();z=select(t);out=context(z)
    out.to_csv(R/'seeds.csv',index=False,float_format='%.7f')
    print(out.shape)
    print(out[['key','layer','lon','lat','main','robust','high','transverse','ga_nm','oi18_km','ship_km','category']].head(14).round(4).to_string(index=False))

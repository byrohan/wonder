"""Find conditional overlap common to five post-selected advection cases and test it."""
from .common_views import *
from shapely.geometry import mapping
import json
def settings():
    d=pd.read_csv(R/'wv_more.csv')
    return [(v.depth,v.fraction,v.turn,v.centre)for v in d[d.interior>0].itertuples()]
def samples(size):
    a,b=swaths()
    # Restrict for fine-resolution check to northern half after looking at the coarse hits.
    u,v=inside(a.intersection(sh.box(-50000,15000,50000,100000)),size)
    near=sh.distance(a.boundary,sh.points(*ne(u,v)))
    return u,v,near
def evalcase(x,y,cfg,step=1):
    dep,coef,theta,cen=cfg
    A,B=swaths()
    out=[]
    for m in ['glob','g12']:
        xx,yy=integrate(x,y,WV1,WV2,(dep,coef,theta),model=m,step=step,cen=cen)
        f,g=ne(xx,yy)
        mgn=sh.distance(B.boundary,sh.points(f,g))*np.where(sh.contains_xy(B,f,g),1,-1)
        out.append(dict(lon=xx,lat=yy,margin=mgn))
    return out
def inspect(size=125):
    a,b,c=samples(size)
    rows=[];results=[]
    for case in settings():
        p,q=evalcase(a,b,case)
        d,t,h,centre=case
        ok=(c>2000)&(p['margin']>2000)&(q['margin']>2000)
        # Forward round trips and mask on both reference arcs.
        where=np.flatnonzero(ok)
        good=np.ones(len(where),bool)
        for m in ['glob','g12']:
            ds=[]
            x,y=integrate(a[ok],b[ok],WV1,CRASH,(d,t,h),model=m,step=1,cen=centre)
            for side in ['ref','ga']:ds.append(np.abs(distance(x,y,side)))
            good&=np.maximum(*ds)<=46.3
            x1,y1=integrate(x,y,CRASH,WV1,(d,t,h),model=m,step=1,cen=centre)
            err=GEOD.inv(a[ok],b[ok],x1,y1)[2]
            rows.append(dict(step=size,depth=d,frac=t,angle=h,centre=centre,product=m,n=len(where),lo=np.min(y),hi=np.max(y),
                     close_n=sum(np.maximum(*ds)<=46.3),return_err_med_m=np.nanmedian(err),return_err_max_m=np.nanmax(err)))
        keep=np.zeros(len(a),bool);keep[where[good]]=True
        results.append(keep)
    hits=np.array(results).sum(0)
    print(size,'hits',np.bincount(hits),'area',np.bincount(hits)*size**2*1e-6,flush=True)
    return pd.DataFrame(rows),a,b,hits
def export():
    items=[]
    for pitch in [250,125,50]:
        df,a,b,hits=inspect(pitch)
        items.append(df)
    pd.concat(items).to_csv(R/'wv_guard.csv',index=False,float_format='%.7f')
    selected=hits==len(settings())
    if not selected.any():return
    x,y=a[selected],b[selected]
    vals={};rows=[]
    for j,cfg in enumerate(settings()):
        for m,p in zip(['glob','g12'],evalcase(x,y,cfg)):
            d,t,h,cen=cfg
            u,v=integrate(x,y,WV1,CRASH,(d,t,h),model=m,step=1,cen=cen)
            vals.setdefault(m,[]).append(np.c_[p['lon'],p['lat']])
            rows.append(dict(case=j,depth=d,fraction=t,angle=h,cen=cen,model=m,lon=np.median(p['lon']),lat=np.median(p['lat']),
                       margin_min_m=np.min(p['margin']),origin_lon=np.median(u),origin_lat=np.median(v),origin_min_lat=np.min(v),origin_max_lat=np.max(v)))
    pd.DataFrame(rows).to_csv(R/'wv_conditional.csv',index=False,float_format='%.7f')
    values={'first':np.c_[x,y],**{k:np.concatenate(t)for k,t in vals.items()}}
    features=[]
    for k,val in values.items():
        e,n=ne(*val.T)
        if k=='first':
            # Union of 50 m cells rather than joining separated samples.
            hull=full(sh.union_all(sh.box(e-25,n-25,e+25,n+25),grid_size=.01))
            kind='March 29. Sample cells, 50 m grid'
        else:
            hull=full(sh.convex_hull(sh.multipoints(sh.points(e,n))))
            kind='April 1. Convex envelope of predictions, '+k
        allowed=[r['id']for r,p in records() if (k=='first')==r['time_start'].startswith('2014-03-29') and p.intersects(hull)]
        props=dict(case=k,scope=kind,centroid_lon=hull.centroid.x,centroid_lat=hull.centroid.y,
                   area_km2=metrics(hull).area/1e6,granules=' '.join(allowed),caution='Image archive lookup only. No detection or incident location inferred.')
        print(k,props['centroid_lon'],props['centroid_lat'],props['area_km2'],allowed)
        features.append(dict(type='Feature',geometry=mapping(hull),properties=props))
    (R/'wv_windows.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features),separators=(',',':'))+'\n')
if __name__=='__main__':export()

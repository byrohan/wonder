"""Test the edge-of-frame effect with alternative assumed drift settings and timing."""
from .common_views import *
from shapely.geometry import mapping
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
def run():
    A,B=swaths()
    a,b=inside(A,500)
    def test(spec):
        d,frac,deg,cen=spec
        t=3
        locs=[]
        for model in ['glob','g12']:
            x,y=integrate(a,b,WV1,WV2,(d,frac,deg),model=model,step=t,cen=cen)
            ok=sh.contains_xy(B,*ne(x,y))
            locs.append(ok)
            if not ok.any():break
        shared=np.logical_and.reduce(locs)
        data=dict(depth=d,fraction=frac,turn=deg,centre=cen,geometric=shared.sum(),here25=0,interior=0)
        if not shared.any():return data
        u,v=a[shared],b[shared]
        rr,ss=[fit(u,v,m,(d,frac,deg),t,cen,B)for m in ['glob','g12']]
        worst=np.maximum(rr['d'],ss['d'])
        ok=worst<=46.3
        if not ok.any():return data
        clear=sh.distance(A.boundary,sh.points(*ne(u[ok],v[ok])))
        for p in [rr,ss]:
            clear=np.minimum(clear,sh.distance(B.boundary,sh.points(*ne(p['x'][ok],p['y'][ok]))))
        data.update(here25=ok.sum(),interior=(clear>2000).sum(),max_clear=np.max(clear),x=np.median(u[ok]),y=np.median(v[ok]),med1=np.median(rr['ay'][ok]),med2=np.median(ss['ay'][ok]))
        return data
    pars=list(product([0,15],np.arange(1,3.1,.25)/100,[-20,-10,0,10,20],[0,.5]))
    build();vel(0);vel(15);g12(0);g12(15);air()
    with ThreadPoolExecutor(max_workers=2)as pool:out=list(pool.map(test,pars))
    df=pd.DataFrame(out)
    df.to_csv(R/'wv_more.csv',index=False,float_format='%.6f')
    print('shared, admissible, interior',sum(df.geometric>0),sum(df.here25>0),sum(df.interior>0),'of',len(df))
    print(df.nlargest(6,'here25').round(3).to_string(index=False))
def window():
    A,B=swaths()
    a,b=inside(A,125)
    name='surface2'
    i,j=integrate(a,b,WV1,WV2,name,model='glob',step=1)
    ids=sh.contains_xy(B,*ne(i,j));a,b=a[ids],b[ids]
    g1=fit(a,b,'glob',name,1,.5,B);g2=fit(a,b,'g12',name,1,.5,B)
    ok=g1['hit']&g2['hit']&(g1['d']<46.3)&(g2['d']<46.3)
    assert ok.sum()==286
    feats=[];rows=[]
    for k,x,y,poly in [('Mar29',a,b,A),('Apr01_glob',g1['x'],g1['y'],B),('Apr01_g12',g2['x'],g2['y'],B)]:
        pts=sh.points(*ne(x[ok],y[ok]))
        hull=sh.convex_hull(sh.multipoints(pts))
        geo=full(hull)
        ids=[]
        for raw,p in records():
            if (k=='Mar29')!=raw['time_start'].startswith('2014-03-29'):continue
            if p.intersects(geo):ids.append(raw['id'])
        clear=sh.distance(poly.boundary,pts)
        props=dict(key=k,kind='Conditional image lookup only',name=name,median_clear_m=np.median(clear),granules=' '.join(ids))
        rows.append(dict(**props,lon=geo.centroid.x,lat=geo.centroid.y,area_hull_km2=hull.area*1.e-6,max_clear_m=clear.max()))
        feats.append(dict(type='Feature',geometry=mapping(geo),properties=props))
    (R/'image_windows.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=feats),separators=(',',':'))+'\n')
    pd.DataFrame(rows).to_csv(R/'image_windows.csv',index=False,float_format='%.7f')
    print(pd.DataFrame(rows).round(3).to_string(index=False))
if __name__=='__main__':window();run()

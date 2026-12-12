"""Independent checks of the Q13 export using polygon tests and geodesic measurements."""
from .gp_layout import *
from .gp_query import lines,nearest
from grid import open_all
from rasterio.windows import Window
from grid import GEOD
import shapely as sh
import json
def verify():
    ft=json.load(open(R/'gp_query.geojson'))['features'][0]
    g=sh.geometry.shape(ft['geometry'])
    q=ft['properties']
    assert g.is_valid and g.contains(sh.Point(q['lon'],q['lat']))
    g0=sh.transform(g,P.transform,interleaved=False)
    assert abs(g0.area-1800000)<.01
    ellip=abs(GEOD.geometry_area_perimeter(g)[0])
    assert abs(ellip-1800000)<4000
    query=json.load(open('results/visibility/query.geojson'))['features'][-1]
    shape=sh.transform(sh.geometry.shape(query['geometry']),P.transform,interleaved=False)
    assert g0.difference(shape).area<.01
    # Test each source centre directly against the geographic export, using small row blocks.
    layers=open_all()
    results=[]
    for k,ds in layers.items():
        lon,lat,u,v=sh.bounds(sh.transform(g0.buffer(3000.),BACK.transform,interleaved=False))
        r,c=ds.index(lon,v);y1,x1=ds.index(u,lat)
        num=valid=0;best=2500.
        for y in range(max(0,r-1),min(ds.height,y1+2),200):
            x=max(0,c-1);w=min(x1+2,ds.width)-x
            if w<=0:continue
            a=ds.read(1,window=Window(x,y,w,min(ds.height-y,200)))
            xx,yy=ds.transform*(np.arange(x,x+a.shape[1])[None,:]+.5,np.arange(y,y+a.shape[0])[:,None]+.5)
            mask=sh.contains_xy(g,xx,yy)
            ok=(a>0)&(a<256)
            num+=mask.sum();valid+=(ok&mask).sum()
            if k=='gp' or not ok.any():continue
            # Analytic point-to-rectangle distances via UTM corner vectors, verify minimum in Shapely.
            xg,yg=P.transform(xx[ok],yy[ok])
            st=np.array(P.transform(q['from_lon'],q['from_lat']))
            en=np.array(P.transform(q['to_lon'],q['to_lat']))
            L=np.linalg.norm(en-st);ex,ey=(en-st)/L
            s=(xg-st[0])*ex+(yg-st[1])*ey
            t=(yg-st[1])*ex-(xg-st[0])*ey
            dist=np.hypot(np.maximum(np.maximum(-s,s-L),0),np.maximum(abs(t)-100,0))
            i=dist.argmin()
            if dist[i]<best:
                best=sh.distance(g0,sh.Point(xg[i],yg[i]))
                assert abs(best-dist[i])<.001
        print(k,num,valid,best)
        assert valid==q[k]
        if k=='gp':assert num==valid
        else:assert best>1480
        results.append(dict(layer=k,centres=num,positive=valid,limit_m=2500,nearest_to_box=0 if k=='gp'else best))
    for ds in layers.values():ds.close()
    pd.DataFrame(results).to_csv(R/'gp_independent.csv',index=False,float_format='%.6f')
    print('UTM m², ellipsoid m²',g0.area,ellip)
    a=nearest(g0,lines())[0]
    assert abs(a[0]-q['ship_box_m'])<.01
    # Validate nominal offsets against the unrounded geometry of the chart fit and
    # closest point on the UTM line in a local ellipsoid approximation.
    from phoenix import recover
    o,n,w=recover()[6]
    Q=sh.get_coordinates(g0)
    print('difference from unrounded',np.max(abs((Q-ZERO)@NW-(Q-o)@w)))
    import pyproj
    x,y=sh.get_coordinates(g).T
    scale=pyproj.Proj(32746).get_factors(x,y).meridional_scale
    print('grid scale',min(scale),max(scale))
    for j in (11,13,15):
        lin=posline(j)
        u,v=BACK.transform(*(o+((Q-o)@n)[:,None]*n+lin*w).T)
        dd=GEOD.inv(x,y,u,v)[2]
        print(j,dd.min(),dd.max())
        if j==11:assert dd.min()>1150
        if j==13:assert dd.max()<450
if __name__=='__main__':verify()

"""Locate alternate Phase 2 display support around a previously traced LPD."""
import json
import shapely as sh
from scipy.spatial import cKDTree
from contacts import public,arc
from grid import open_all,local
from survey_arc import ga,closest
from quality_control import P,B,segments,np,pd,G
from visibility import R,ROOT
from shiplegs import segments as trips
from compare_public import SOURCES
from rasterio.windows import Window
def chart():
    n='oi-2018-coverage-traced'
    p=public(n+'.json','https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/'+n+'.geojson',SOURCES[n])
    return sh.union_all([sh.make_valid(sh.geometry.shape(i['geometry']))for i in json.loads(p.read_text())['features']])
def linear(d,seg):
    a,b,c,e=seg
    x,y=np.array(P(a,b)),np.array(P(c,e))
    u=(y-x)/np.linalg.norm(y-x)
    return x+d[...,None]*u
def nearest(data,points,max_m=1600):
    # UTM distance to closest positive native pixel centre in each alternate layer.
    # Raster bbox pad > 1.6 km on both axes at these sites, all inside UTM 46S.
    lo,la=B(*points.T)
    result={}
    for k,im in data.items():
        if k=='gp': continue
        ds=np.full(len(points),float(max_m))
        for l in range(0,len(points),160):
            ix=slice(l,l+160);x,y=lo[ix],la[ix]
            r,c=im.index(x.min()-.023,y.max()+.023)
            j,i=im.index(x.max()+.023,y.min()-.023)
            r,c=max(0,r),max(0,c); i,j=min(i+1,im.width),min(j+1,im.height)
            if i<=c or j<=r:continue
            w=im.read(1,window=Window(c,r,i-c,j-r))
            v,u=np.nonzero((w>0)&(w<256))
            if not len(u):continue
            pts=np.column_stack(P(*(im.transform*(u+c+.5,v+r+.5))))
            ds[ix]=np.minimum(ds[ix],cKDTree(pts).query(points[ix])[0])
        result[k]=ds
    return result
def run():
    survey=sh.transform(chart(),P,interleaved=False)
    ships=[]; nav=[]
    for k,t,z,h,kn,good in trips():
        coords=np.column_stack(P(*z.T))
        lines=sh.linestrings(np.stack((coords[:-1],coords[1:]),axis=1)[good])
        ships.append((k,sh.union_all(lines),lines,t[:-1][good],t[1:][good],kn[good]))
    records=[];data=open_all(); route=[]; windows=[]; geom=[]
    for k,seg in enumerate(segments,1):
        a,b,c,d=seg
        l=np.linalg.norm(np.subtract(P(c,d),P(a,b)))
        s=np.linspace(0,l,int(np.ceil(l/25))+1)
        ds=s[1];pts=linear(s,seg);pos=sh.points(pts)
        dist=nearest(data,pts)
        y=np.minimum.reduce(list(dist.values()))
        tr=sh.distance(survey,pos);x,lat=B(*pts.T)
        az=G.inv(x,lat,np.full_like(x,95.3),np.full_like(x,-33.177))[2]
        frame=pd.DataFrame(dict(segment=k,metre=s,lon=x,lat=lat,other_m_cap1600=y,oi2018_m=tr,review_origin_m=az))
        feature=sh.LineString(pts)
        for name,ls,lines,t,u,kn in ships:
            if sh.is_empty(ls):continue
            dst=sh.distance(feature,lines);j=dst.argmin()
            frame[name]=sh.distance(ls,pos)
            nav.append(dict(segment=k,vessel=name,closest_utm_m=dst[j],from_utc=t[j],to_utc=u[j],kn=kn[j]))
        records.append(frame)
        # Conservative whole-interval guarantee via 25 m steps. Allow 5 m for pixel half-diagonal and 13 m sample interpolation.
        ok=(y>418)&(tr>3013)
        bands=np.where(np.diff(np.r_[False,ok,False]))[0].reshape(-1,2)
        for i,j in bands:
            if j-i<2:continue
            length=s[j-1]-s[i]
            windows.append(dict(segment=k,km=length/1000,from_lon=x[i],from_lat=lat[i],to_lon=x[j-1],to_lat=lat[j-1],min_other_m_cap1600=y[i:j].min(),min_2018_m=tr[i:j].min()))
        g=dict(segment=k,utm_km=l*.001,min_alt_m_cap1600=y.min(),km_over_418=sum(s[j-1]-s[i]for i,j in bands)/1000,trace_min_m=sh.distance(feature,survey),trace_inside_m=feature.intersection(survey).length,arc_ga_start_nm=closest(ga(),(a,b))/1852,arc_ga_end_nm=closest(ga(),(c,d))/1852,arc_alt_start_nm=closest(arc(),(a,b))/1852,arc_alt_end_nm=closest(arc(),(c,d))/1852)
        print(g,flush=True)
        route.append(g)
        geom.append(dict(type='Feature',properties=dict(id='LPD'+str(k),purpose='R6 map trace only. Verify actual LPD polygons and later swaths.',**g),geometry=sh.geometry.mapping(sh.LineString(np.c_[x,lat]))))
    def save(t,name):
        t.to_csv(R/(name+'.csv'),float_format='%.7f',index=False)
    save(pd.DataFrame(route),'trace');save(pd.DataFrame(nav),'surface')
    save(pd.concat(records),'trace_distances')
    w=pd.DataFrame(windows).sort_values('km',ascending=False);save(w,'stretches')
    print(w.head(10).to_string(index=False))
    (R/'LPD.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=geom))+'\n')
if __name__=='__main__':run()

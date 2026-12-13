"""Locate the disputed part of Wonder R385 by clipping chart pixel cells."""
import argparse,json
import numpy as np
import shapely as sh
from shapely.geometry import mapping
from shapely.affinity import affine_transform
from chart_scale import Chart,ROT,CENTRE,A,REF,EARTH,pixelmask
from gaps26 import raster, H
from rim import PATCHES

def geographic(xy):
    e,n=(np.array(xy)@ROT).T
    lon,lat,_=EARTH.fwd(np.full(len(e),REF[0]),np.full(len(n),REF[1]),
                        np.rad2deg(np.arctan2(e,n)),np.hypot(e,n)*1852.)
    return np.stack([lon,lat],1)

def cut(chart,origin,matrix,box):
    corners=origin+np.array(box.exterior.coords)@matrix.T
    y,x=np.where(chart.gray)
    i,j=corners.min(0)-1
    k,l=corners.max(0)+1
    take=(x>i)&(y>j)&(x<k)&(y<l)
    if not take.any():return sh.Polygon()
    x=x[take];y=y[take]
    q=sh.coverage_union_all(sh.box(x-.5,y-.5,x+.5,y+.5))
    inv=np.linalg.inv(matrix)
    poly=affine_transform(q,[*inv.ravel(),*(-inv@origin)])
    return sh.intersection(poly,box)

def compute(key='R385'):
    chart=Chart()
    a,b=chart.mult.real,chart.mult.imag
    u=np.array([chart.origin.real,chart.origin.imag])
    B=np.array([[a,b],[b,-a]])@ROT.T
    s,v,r=PATCHES[key]
    box=sh.box(s-r,v-r,s+r,v+r)
    old=cut(chart,u,B,box)
    new=cut(chart,CENTRE,A,box)
    change=sh.difference(old,new)
    print('gray areas in WGS84 tangent chart',old.area,new.area,change.area)
    # Independent dense centre sample as a check on the polygon operations.
    t=(np.arange(600)+.5)/600*2*r-r
    xy=np.stack(np.meshgrid(t+s,t+v),-1).reshape(-1,2)
    m=chart.mask(*(xy@ROT).T)&~pixelmask(chart.gray,CENTRE+xy@A.T)
    assert np.array_equal(m,sh.contains_xy(change,*xy.T))
    assert abs(m.mean()*box.area-change.area)<.02
    print('mesh area',m.mean()*box.area,'box centre',geographic([[s,v]]))
    print('parts',[(p.area,len(p.interiors)) for p in sh.get_parts(change)][:8])
    mask,x,y,step=raster(3600)
    middle=geographic([[s,v]])[0]
    east,north=(middle+[360.,0.]-H)*60
    i=np.flatnonzero(abs(y-north)<9);j=np.flatnonzero(abs(x-east)<9)
    en=np.stack(np.meshgrid(x[j],y[i]),-1).reshape(-1,2)
    ll=H-[360.,0.]+en/60.
    az,_,d=EARTH.inv(np.full(len(en),REF[0]),np.full(len(en),REF[1]),*ll.T)
    en1=np.stack([np.sin(np.deg2rad(az)),np.cos(np.deg2rad(az))],-1)*d[:,None]/1852.
    pts=en1@ROT.T
    use=sh.contains_xy(change,*pts.T)
    np.testing.assert_allclose(geographic(pts),ll,atol=1.e-9,rtol=0.)
    color=(mask[np.ix_(i,j)].ravel()[use]>0).mean()
    print('NOAA density fraction',color,'no colour area',change.area*(1.-color))
    print('centre of area',geographic(change.centroid.coords))
    return box,change,color

def poly_geo(p):
    q=sh.orient_polygons(sh.transform(p,geographic))
    assert q.is_valid
    area=abs(EARTH.geometry_area_perimeter(q)[0])/1852**2
    assert abs(area-p.area)<.02
    print('ellipsoid NM2',area,'bounds',q.bounds)
    return q

def alternate(change):
    # Preserve exactly the same portion of the image. Move it from
    # island registration to the R381 affine registration.
    chart=Chart()
    a,b=chart.mult.real,chart.mult.imag
    origin=np.array([chart.origin.real,chart.origin.imag])
    old=np.array([[a,b],[b,-a]])@ROT.T
    Q=np.linalg.inv(A)
    T=Q@old;v=Q@(origin-CENTRE)
    alt=affine_transform(change,[*T.ravel(),*v])
    assert alt.is_valid
    np.testing.assert_allclose(alt.area,change.area*abs(np.linalg.det(T)))
    print('Other alignment, area and centre',alt.area,geographic(alt.centroid.coords))
    print('Distance between centroids',alt.centroid.distance(change.centroid))
    return alt

def output(path):
    box,change,color=compute()
    geo=[]
    for key,title,p in [('R385','Northern chart comparison, 10 NM square',box),
                        ('rimChange','Gray on the island alignment only',change),
                        ('rimAlternate','Same chart pixels under R381',alternate(change))]:
        cent=geographic(p.centroid.coords)[0]
        props=dict(name=title,id=key,area_sq_nm=p.area,lon=cent[0],lat=cent[1],
                source='Nauticos combined chart, Wonder R381 and R385, Slate RIM.md',
                description='Map comparison for historical research only. No contact, search clearance or navigational information.')
        if key=='rimChange':props.update(depth_color_fraction=color)
        geo.append(dict(type='Feature',properties=props,geometry=mapping(poly_geo(p))))
    other,area,_=compute('R389')
    both=area.intersection(change)
    print('Shared disagreement',both.area,'fraction of R385',both.area/change.area)
    for key,title,p in [('R389','Survey records square from R389',other),
                        ('R389change','R389 disagreement area',area)]:
        cent=geographic(p.centroid.coords)[0]
        props=dict(name=title,id=key,area_sq_nm=p.area,lon=cent[0],lat=cent[1],
                source='Nauticos combined chart, Wonder R381 and R389, Slate RIM.md',
                description='For checking records only. No evidence of wreckage.')
        geo.append(dict(type='Feature',properties=props,geometry=mapping(poly_geo(p))))
    if path:
        with open(path+'.geojson','w') as f:
            f.write(json.dumps(dict(type='FeatureCollection',features=geo),indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out')
    output(p.parse_args().out)

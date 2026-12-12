"""Compare alternative threshold and tiling choices. All areas are display areas."""
import json
from itertools import product
import numpy as np, pandas as pd
import shapely as sh
from shapely.geometry import mapping
from pyproj import Transformer
from scipy.ndimage import label
from visibility import R,D
from detail_map import grow,polygons,keys,G
from terrain_context import terrain
from contacts import arc,contacts
from grid import local,open_all
from survey_arc import ga,closest
from blocks import polygons as blocks
from corridor import chart
from shiplegs import segments as trips
def locations():
    shapes=[];rows=[]
    for off in (0,10):
        d=pd.read_csv(D/f'blocks{off}.csv')
        for how,k in product(['single','dual'],keys):
            for strict in (False,True):
                t=d[d.layer==k]
                t=t[t.single] if how=='single' else t[t.also_low>=.5]
                if strict:t=t[(t.span<=6)&(t.gradient<=2)]
                groups=grow(t,minimum=2)[:20]
                order=sorted(groups,key=lambda x:-x.area.sum())
                for i,u in enumerate(order[:8],1):
                    p=polygons(k,u,off)
                    assert p.is_valid
                    a=abs(G.geometry_area_perimeter(sh.orient_polygons(p))[0])*.000001
                    assert abs(a-u.area.sum()*.000001)<.00001
                    rows.append(dict(policy=how,layer=k,strict=strict,offset=off,rank=i,tiles=len(u),km2=a,lon=p.centroid.x,lat=p.centroid.y,
                                median_span=u.span.median(),median_gradient=u.gradient.median(),median_level=u.avg.median()))
                    shapes.append(p)
    t=pd.DataFrame(rows)
    t.to_csv(R/'ranks.csv',float_format='%.7f',index=False)
    return t,shapes
def area(p):
    if p.is_empty:return 0
    return abs(G.geometry_area_perimeter(sh.orient_polygons(p))[0])*1e-6
def run():
    t,p=locations()
    top=chart()
    c=list(contacts());trips_data=list(trips())
    geoms=[];details=[];ids=['T1','T2','T3','D1','P1']
    requests=[('single','tow',1,False),('single','tow',2,False),('single','tow',3,False),
              ('dual','tow',1,False),('single','gp',1,True)]
    to=Transformer.from_crs(4326,3857,always_xy=True).transform
    with terrain() as bath:
        for code,(how,k,rank,base) in zip(ids,requests):
            ready=t[(t.policy==how)&(t.layer==k)]
            i=ready[(ready.offset==0)&(ready.strict==base)&(ready['rank']==rank)].index[0]
            g=p[i]
            if how=='dual':
                # Only count the area within a low-detail AUV tile as well.
                def exact(q,off):
                    d=pd.read_csv(D/f'blocks{off}.csv')
                    z=d[(d.layer=='auv')&(abs(d.lon-q.centroid.x)<.05)&(abs(d.lat-q.centroid.y)<.05)]
                    return q.intersection(polygons('auv',z,off))
                g=exact(g,0)
            variants={'baseline':g}
            for off,st in [(10,base),(0,True),(10,True)]:
                if base and not off:continue
                pp=[p[j]for j in ready[(ready.offset==off)&(ready.strict==st)].index]
                if not pp: continue
                u=max(pp,key=lambda z:z.intersection(g).area)
                if not u.intersects(g):continue
                if how=='dual' and not st:u=exact(u,off)
                variants[('tight' if st else 'primary')+str(off)]=u
            both=g.intersection(variants['tight10' if base else 'primary10'])
            tight=both
            for v in variants.values():tight=tight.intersection(v)
            tf=local(g.centroid.x,g.centroid.y)
            disk=sh.maximum_inscribed_circle(sh.transform(both,tf.transform,interleaved=False),tolerance=.5)
            pt=tf.transform(*disk.coords[0],direction='INVERSE')
            x,y=pt
            v=sh.Point(0,0);pr=local(x,y).transform
            block=next((name for name,shape in blocks(pr).items() if shape.contains(v)),None)
            closest_c=min([(G.inv(x,y,*s['lonlat'])[2]/1e3,s['CONTACT_RE'])for s in c])
            vessel=min([(min(np.hypot(*pr(*xy.T)))*.001,name)for name,_,xy,*_ in trips_data])
            r,z=bath.index(*to(x,y))
            a=bath.read(1,window=((r-4,r+5),(z-4,z+5)),masked=True)
            row=dict(id=code,layer=k,method=how,threshold='strict' if base else 'main',lon=x,lat=y,
                     block=block,km2=area(g),two_grid_intersection_km2=area(both),
                     tight_common_km2=(None if how=='dual' else area(tight)),inscribed_radius_m=disk.length,
                     ga_nm=abs(closest(ga(),pt))/1852,alt_nm=abs(closest(arc(),pt))/1852,
                     nearest_record=closest_c[1],record_km=closest_c[0],
                     oi18_trace_km=sh.transform(top,pr,interleaved=False).distance(v)/1e3,
                     nearest_surface_fix_km=vessel[0],trip=vessel[1],depth_m=-float(a[4,4]),relief9x9_m=float(a.max()-a.min()))
            print(row,flush=True)
            details.append(row)
            # Export agreement between the two grids, per decision above.
            shape=sh.union_all([v for v in sh.get_parts(both) if v.geom_type=='Polygon'])
            geoms.append(dict(type='Feature',geometry=mapping(sh.orient_polygons(shape)),properties={**row,'meaning':'Area shared by the two tilings. Image characteristics only. Not a coverage determination.'}))
    pd.DataFrame(details).to_csv(R/'patches.csv',index=False,float_format='%.7f')
    (R/'patches.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=geoms),indent=1)+'\n')
if __name__=='__main__':run()

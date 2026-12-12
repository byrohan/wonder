"""Local-only WGS84 polygon comparison. Requires shapely>=2.1, pyproj>=3.6."""
import argparse, csv, json, sys
from pathlib import Path
import shapely
from shapely.geometry import shape,mapping
from pyproj import Transformer

def polygons(geom):
    if geom.is_empty:return
    if geom.geom_type=='Polygon':
        yield geom
    elif geom.geom_type in ('MultiPolygon','GeometryCollection'):
        for part in geom.geoms:yield from polygons(part)

def records(p):
    obj=json.loads(Path(p).read_text(encoding='utf-8-sig'))
    if 'crs' in obj:raise ValueError('Supply WGS84 GeoJSON without a custom CRS')
    if obj['type']!='FeatureCollection':raise ValueError('Expected a FeatureCollection')
    for f in obj['features']:
        if not f.get('geometry'):raise ValueError('Null geometry in '+str(p))
        g=shapely.force_2d(shape(f['geometry']))
        if g.is_empty or g.geom_type not in ('MultiPolygon','Polygon'):
            raise ValueError('Expected non-empty polygons, not lines or points')
        a,b,c,d=g.bounds
        if not (-180<=a<=c<=180 and -90<=b<=d<=90):
            raise ValueError('Check WGS84 longitude, latitude order')
        yield (f.get('properties') or {}),g

def compare(sites,inputs,residual_file=None,repair=False):
    regions=[];fixed=0
    for source in inputs:
        for _,g in records(source):
            if not g.is_valid:
                if not repair:raise ValueError('Invalid polygon. Inspect before using --repair')
                fixed+=1
                g=shapely.make_valid(g)
            regions.extend(polygons(g))
    if not regions:raise ValueError('No input polygons')
    data=shapely.union_all(regions)
    rows=[];residual=[]
    for props,g in records(sites):
        if not g.is_valid:raise ValueError('Invalid lookup polygon')
        x,y=props['reference_lon'],props['reference_lat']
        crs=f'+proj=aeqd +lon_0={x} +lat_0={y} +ellps=WGS84'
        tr=Transformer.from_crs(4326,crs,always_xy=True)
        def metric(obj):
            return shapely.transform(shapely.segmentize(obj,.002),tr.transform,interleaved=False)
        target=metric(g)
        layer=metric(data)
        post=0
        if not layer.is_valid:
            if not repair:raise ValueError('Check geometry after reprojection')
            post=1
            layer=shapely.union_all(list(polygons(shapely.make_valid(layer))))
            if layer.is_empty or not layer.is_valid:raise ValueError('Cannot repair projection')
        rem=target.difference(layer)
        rows.append(dict(code=props['code'],source_repairs=fixed,projected_repair=post,
                    area_km2=round(target.area/1e6,6),intersection_pct=round(100*target.intersection(layer).area/target.area,5),
                    outside_km2=round(rem.area/1e6,6),min_distance_km=round(target.distance(layer)/1000,5)))
        if residual_file:
            for poly in polygons(rem):
                geo=shapely.transform(poly,lambda a,b:tr.transform(a,b,direction='INVERSE'),interleaved=False)
                residual.append(dict(type='Feature',properties=dict(code=props['code'],meaning='Outside supplied polygons only. Coverage unknown.'),
                                     geometry=mapping(shapely.orient_polygons(geo))))
    if residual_file:
        with Path(residual_file).open('x',encoding='utf-8') as fp:
            json.dump(dict(type='FeatureCollection',features=residual),fp)
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('polygons',nargs='+',type=Path,help='GeoJSON FeatureCollections of coverage polygons')
    p.add_argument('--sites',type=Path,default=Path(__file__).parent/'results'/'MH370-records.geojson')
    p.add_argument('--repair',action='store_true',help='Apply make_valid and keep only the polygonal parts')
    p.add_argument('--residual',type=Path,help='Optional new GeoJSON output. Existing files are never replaced.')
    args=p.parse_args()
    rows=compare(args.sites,args.polygons,args.residual,args.repair)
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
    wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()

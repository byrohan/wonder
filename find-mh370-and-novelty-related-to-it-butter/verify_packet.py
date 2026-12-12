"""Test both geographic formats independently and check agreement with the R30 masks."""
import json,shapely
import numpy as np
from xml.etree import ElementTree as ET
from grid import RESULTS,GEOD,SITES,shapes,local
from stripcheck import P,BOX
from evidence import export
def ring(node):
    coords=node.find('.//{*}coordinates').text.split()
    return [tuple(map(float,e.split(',')[:2])) for e in coords]
def main():
    fc=json.loads((RESULTS/'MH370-records.geojson').read_text())
    features=fc['features']
    doc=ET.parse(RESULTS/'MH370-records.kml')
    marks=doc.findall('.//{*}Placemark')
    assert len(features)==len(marks)==3
    exact=shapes('records')
    rows=[]
    for f,place in zip(features,marks):
        props=f['properties']
        g=shapely.geometry.shape(f['geometry'])
        code=props['code']
        assert place.find('{*}name').text.startswith(code+' | ')
        polygons=[]
        for p in place.findall('.//{*}Polygon'):
            out=ring(p.find('{*}outerBoundaryIs'))
            holes=[ring(h) for h in p.findall('{*}innerBoundaryIs')]
            polygons.append(shapely.Polygon(out,holes))
        kml=shapely.MultiPolygon(polygons)
        ref=shapely.Point(props['reference_lon'],props['reference_lat'])
        assert kml.is_valid and g.is_valid and g.contains(ref) and kml.contains(ref)
        project=local(ref.x,ref.y).transform
        xy=shapely.transform(g,project,interleaved=False)
        uv=shapely.transform(kml,project,interleaved=False)
        delta=xy.symmetric_difference(uv).area
        maxdiff=shapely.hausdorff_distance(xy,uv)
        assert maxdiff<.001 and delta<10
        if code!='E':
            assert exact[dict(S=7,N=6)[code]].equals(g)
        else:
            a=shapely.transform(g,P.transform,interleaved=False)
            assert abs(a.area-shapely.Polygon(BOX).area)<.01
        rows.append(dict(id=code,parts=len(polygons),vertices=len(shapely.get_coordinates(g)),
                    geodesic_km2=round(abs(GEOD.geometry_area_perimeter(g)[0])/1e6,7),
                    kml_geojson_xor_m2=round(delta,6),kml_geojson_boundary_m=round(maxdiff,8)))
        print(rows[-1])
    export('geometry_check',rows)
if __name__=='__main__':main()

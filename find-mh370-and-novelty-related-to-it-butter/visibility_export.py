"""Create interoperable WGS84 verification polygons and test the offline comparator."""
from visibility import R
from compare_coverage import compare
import shapely as sh
import json,xml.etree.ElementTree as ET
def run():
    features=[]
    k='{http://www.opengis.net/kml/2.2}'
    ET.register_namespace('',k[1:-1])
    root=ET.Element(k+'kml')
    doc=ET.SubElement(root,k+'Document')
    def text(p,key,val):
        q=ET.SubElement(p,k+key);q.text=str(val)
    text(doc,'name','MH370 | Visibility records review')
    for source,colour in [('query','ff6a7600'),('patches','ff1e53e8')]:
        folder=ET.SubElement(doc,k+'Folder')
        text(folder,'name','Documented lower detection | approximate traces' if source=='query' else 'Display checks only')
        for f in json.loads((R/(source+'.geojson')).read_text())['features']:
            fields=f['properties'];g=sh.geometry.shape(f['geometry'])
            assert g.is_valid
            ref=g.representative_point().coords[0] if source=='query' else (fields['lon'],fields['lat'])
            fields.update(code=fields['id'],reference_lon=ref[0],reference_lat=ref[1])
            features.append(f)
            p=ET.SubElement(folder,k+'Placemark')
            text(p,'name',fields['id']+' | records check')
            text(p,'description',fields['meaning'])
            sty=ET.SubElement(p,k+'Style');line=ET.SubElement(sty,k+'LineStyle')
            text(line,'color',colour);text(line,'width',2)
            text(ET.SubElement(sty,k+'PolyStyle'),'color','45'+colour[2:])
            many=ET.SubElement(p,k+'MultiGeometry')
            for part in sh.get_parts(g):
                assert part.geom_type=='Polygon'
                poly=ET.SubElement(many,k+'Polygon')
                for j,r in enumerate([part.exterior,*part.interiors]):
                    ring=ET.SubElement(ET.SubElement(poly,k+('innerBoundaryIs' if j else 'outerBoundaryIs')),k+'LinearRing')
                    text(ring,'coordinates',' '.join(f'{x:.10f},{y:.10f},0'for x,y in r.coords))
    p=R/'visibility.geojson';p.write_text(json.dumps(dict(type='FeatureCollection',features=features),allow_nan=False)+'\n')
    ET.ElementTree(root).write(R/'visibility.kml',encoding='utf-8',xml_declaration=True)
    places=ET.parse(R/'visibility.kml').findall('.//'+k+'Placemark')
    for f,place in zip(features,places,strict=True):
        parts=[]
        for poly in place.findall('.//'+k+'Polygon'):
            rings=[[[float(x) for x in xyz.split(',')[:2]] for xyz in c.text.split()]for c in poly.findall('.//'+k+'coordinates')]
            parts.append(sh.Polygon(rings[0],rings[1:]))
        assert sh.hausdorff_distance(sh.union_all(parts),sh.geometry.shape(f['geometry']))<1e-9
    assert len(features)==8
    rows=compare(p,[p])
    assert all(r['intersection_pct']>=99.999 for r in rows)
    print('KML, GeoJSON, self-overlay',[(row['code'],row['area_km2'])for row in rows])
if __name__=='__main__':run()

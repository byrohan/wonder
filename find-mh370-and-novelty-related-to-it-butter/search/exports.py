"""Geographic records index. Never mix imagery dates with seafloor locations."""
from pathlib import Path
import xml.etree.ElementTree as ET
from shapely.geometry import shape
import json
from .terrain_grid import geo,R
TASKS=[
 ('Q13','Go Phoenix Z2L13','First quality record','Obtain original quality polygon and accepted returns from Z2L11, 13, 15 and later vehicle missions. Derived rectangle from Pink R6.'),
 ('V5448-06589','Fugro 17NW','First terrain record','Block 16A. Inspect 16NW through 18NW, infill and usable views from the southeast. Nominal views depend on line placement.'),
 ('S','Fugro 22NW','Public image blank','Inspect the handoff at 18A and 19A, original side scan and multibeam under the vehicle.'),
 ('N','Go Phoenix Z2L6','Public image blank','Check central multibeam and neighbouring lines Z2L4 and Z2L8.'),
 ('V2545-09945','Go Phoenix Z2L23','Likely later activity nearby','Check 2018 underwater missions first. Modelled shadow, no verified gap.'),
 ('V3332-09522','Go Phoenix Z2L18','Deprioritised example','No complete obstruction in the fitted geometry test.'),
 ('V5109-06856','Fugro 24NW','Secondary terrain record','Check outer lines 23NW to 25NW and any views from the southeast.'),
 ('V4831-07939','Fugro south-east','Deprioritised example','The fitted survey removes complete obstruction at the 150 m shift setting.'),
 ('V6873-05420','Southern slope','Control near another product','AUV image occurs within about 260 m. Check vehicle coverage before further review.')]
def create():
    src={a['properties']['code']:a['geometry'] for a in json.load(open('results/MH370-records.geojson'))['features']}
    src['Q13']=json.load(open(R/'gp_query.geojson'))['features'][0]['geometry']
    f=[]
    for idx,(code,title,kind,question)in enumerate(TASKS,1):
        g=src.get(code)or dict(type='Point',coordinates=geo(*map(int,code[1:].split('-'))))
        a=shape(g);assert a.is_valid
        name=f'{idx:02d}   {title}'
        desc=kind+'. '+question+' Archive lookup only. No aircraft identification, confirmed gap or suggested search boundary.'
        f.append(dict(type='Feature',properties=dict(id=code,name=name,category=kind,description=desc),geometry=g))
    (R/'lookups.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=f),indent=1)+'\n')
    def node(p,tag,text=None):
        x=ET.SubElement(p,tag)
        if text is not None:x.text=text
        return x
    def coord(seq):return ' '.join(f'{x:.8f},{y:.8f},0'for x,y in seq)
    def polygon(p,g):
        z=node(p,'Polygon')
        for k,r in enumerate([g.exterior,*g.interiors]):
            node(node(node(z,'outerBoundaryIs'if not k else'innerBoundaryIs'),'LinearRing'),'coordinates',coord(r.coords))
    kml=ET.Element('kml',xmlns='http://www.opengis.net/kml/2.2')
    doc=node(kml,'Document');node(doc,'name','MH370 | Records lookups only')
    for ft in f:
        pl=node(doc,'Placemark');pr=ft['properties'];node(pl,'name',pr['name']);node(pl,'description',pr['description'])
        geom=shape(ft['geometry'])
        if geom.geom_type=='Point':node(node(pl,'Point'),'coordinates',coord(geom.coords))
        else:
            style=node(pl,'Style')
            line=node(style,'LineStyle');node(line,'color','ff5cdcff');node(line,'width','2.5')
            node(node(style,'PolyStyle'),'color','445cdcff')
            if geom.geom_type=='Polygon':polygon(pl,geom)
            else:
                m=node(pl,'MultiGeometry')
                for a in geom.geoms:polygon(m,a)
    ET.indent(kml)
    ET.ElementTree(kml).write(R/'lookups.kml',encoding='utf-8',xml_declaration=True)
    assert len(ET.parse(R/'lookups.kml').findall('.//{*}Placemark'))==9
if __name__=='__main__':create()

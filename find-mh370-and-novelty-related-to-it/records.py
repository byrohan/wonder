"""Offline GIS handoff from published results. WGS84 longitude first."""
from pathlib import Path
import json
import csv
import xml.etree.ElementTree as ET
import numpy as np
import shapely as s
from shapely.geometry import shape,Point,mapping,LineString
from geo import projected,write_csv
from sources import OUT

SCOPE='Released image evidence only. Actual search coverage, quality and aircraft location remain unknown.'
NOTE={6:'Check Go Phoenix Zone 2, planned Z2L6, adjacent lines, navigation, source channels, nadir, edits, quality and infill.',
      7:'Check Fugro Discovery and Equator, northwest corner of 18A and 19A, outer strip, joins, data gap disposition, multibeam and infill.'}
BASE='https://github.com/byrohan/wonder/tree/main/find-mh370-and-novelty-related-to-it'
NS='http://www.opengis.net/kml/2.2'

def read(name):
    return json.loads((OUT/(name+'.geojson')).read_text())['features']

def make():
    table=read('sites')
    assert len(table)==44 and all(shape(q['geometry']).is_valid for q in table)
    shapes=read('two_footprints')
    out=[]
    checks=[]
    for z in sorted(shapes,key=lambda f:f['properties']['rank']):
        props=z['properties']
        key=props['rank']
        place={6:'North',7:'South'}[key]
        p=Point(props['lon'],props['lat'])
        g=shape(z['geometry'])
        assert g.is_valid and g.contains(p)
        q=shape(next(x for x in table if x['properties']['rank']==key)['geometry'])
        G,Q=projected(g),projected(q)
        delta=G.symmetric_difference(Q).area
        meters=G.hausdorff_distance(Q)
        assert meters<5.01 and abs(G.area/1e6-props['km2'])<.00001
        checks.append(dict(site=place,rank=key,blank_m2=round(G.area,3),
                           simplified_m2=round(Q.area,3),changed_m2=round(delta,3),
                           hausdorff_m=round(meters,3),parts=len(s.get_parts(g))))
        note=NOTE[key]+' '+SCOPE
        out.append(dict(type='Feature',geometry=mapping(p),properties=dict(name=place+' record check',
            site=place,meaning=note,evidence='R4, R19, R22' if key==6 else 'R4, R27, R28, R29',source=BASE)))
        props.update(site=place,meaning='Blank on the analysis grid. '+note)
        out.append(z)
    for z in read('labelled_lines'):
        z['properties'].update(site='North')
        out.append(z)
    with (OUT/'a_block_corners.csv').open() as f:
        rows=list(csv.DictReader(f))
    def location(label):
        r=next(r for r in rows if r['corner']==label)
        return float(r['lon']),float(r['lat'])
    for name,ends in [('18A / 19A divider',['18A/19A NW','18A/19A SE']),
                      ('Northwest A margin',['19A/20A NW','18A/19A NW','17A/18A NW'])]:
        g=LineString([location(p) for p in ends])
        out.append(dict(type='Feature',geometry=mapping(g),properties=dict(name=name,site='South',
            meaning='Approximate connections of coarse chart intersections. One map pixel spans about 1.5 km. No official vector boundary.',
            source='Cobalt reconstruction from ATSB Figure 52, 2017 operational report')))
    write_csv('outline_audit.csv',checks)
    assert all(shape(f['geometry']).is_valid for f in out)
    print(checks)
    packet=dict(type='FeatureCollection',name='MH370 survey records checks',features=out)
    (OUT/'records.geojson').write_text(json.dumps(packet,separators=(',',':'),allow_nan=False)+'\n')
    kml(out)

def kml(out):
    def add(parent,kind,value=None):
        z=ET.SubElement(parent,kind)
        if value is not None: z.text=str(value)
        return z
    def coords(g):
        return ' '.join(f'{x:.9f},{y:.9f},0' for x,y in g.coords)
    def draw(p,g):
        geom=add(p,'MultiGeometry' if g.geom_type=='MultiPolygon' else g.geom_type)
        if g.geom_type=='MultiPolygon':
            for part in g.geoms: draw(geom,part)
        elif g.geom_type=='Polygon':
            for i,ring in enumerate([g.exterior,*g.interiors]):
                name='innerBoundaryIs' if i else 'outerBoundaryIs'
                add(add(add(geom,name),'LinearRing'),'coordinates',coords(ring))
        else:
            add(geom,'coordinates',coords(g))
    root=ET.Element('kml',dict(xmlns=NS))
    doc=add(root,'Document')
    add(doc,'name','MH370 survey records checks')
    add(doc,'description',SCOPE+' '+BASE)
    for site in ['North','South']:
        folder=add(doc,'Folder')
        add(folder,'name',site+' records')
        for f in out:
            props=f['properties']
            if props['site']!=site: continue
            g=shape(f['geometry'])
            pm=add(folder,'Placemark')
            add(pm,'name',props['name'])
            add(pm,'description',props['meaning']+' '+props.get('source',props.get('attribution','')))
            if g.geom_type=='Point':
                v=add(pm,'LookAt')
                add(v,'longitude',g.x);add(v,'latitude',g.y);add(v,'range',6500)
            st=add(pm,'Style')
            ln=add(st,'LineStyle')
            add(ln,'color','ff9a7d12' if g.geom_type=='LineString' and props['name']!='Z2L6' else 'ff1b50de')
            add(ln,'width',2.5 if props['name']=='Z2L6' else 1.5)
            if g.geom_type.endswith('Polygon'):
                add(add(st,'PolyStyle'),'color','803875fc')
            draw(pm,g)
    path=OUT/'records.kml'
    ET.ElementTree(root).write(path,encoding='utf-8',xml_declaration=True)
    root2=ET.parse(path)
    assert len(root2.findall('.//{'+NS+'}Placemark'))==len(out)==9

if __name__=='__main__':
    make()

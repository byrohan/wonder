"""Make a WGS84 record request. Three footprints, no inferred ship paths."""
from pathlib import Path
import json,shapely,numpy as np
from xml.etree import ElementTree as ET
from grid import shapes,GEOD,SITES,RESULTS,local
from stripcheck import BACK,BOX,AB,L
CREDIT='Data derived from Geoscience Australia, Governments of Australia, Malaysia and China (2018), CC BY 4.0. Wonder Cobalt R30 and Olive R38. Geographic checks by Butter.'
STATUS='Records lookup only. No verified survey gap or aircraft evidence.'
def areas():
    outline=shapes('records')
    for k,code,name,ref,lookup in [
        (7,'S','Southern deep tow','R27 R30 R34 R68','Fugro Discovery and Equator, 18A/19A, 22NW with 21NW and 23NW plus outer lines and infill'),
        (6,'N','Northern Go Phoenix','R4 R22 R30','Go Phoenix Zone 2, Z2L6, Z2L4, Z2L8 plus multibeam nadir and infill'),
        (0,'E','Equator chart reconciliation','R38 R49 R67 R70 R76','Fugro 13A/13C, Equator AUV tM165, M167, adjacent missions and later Ocean Infinity records')]:
        if k:
            g=outline[k]
            x,y=SITES[k]
            source='Enclosed blank on resampled 25000 cells per degree grid. See R30. Area differs slightly from native.'
        else:
            # Densify sides at <=100 m in UTM before geographic conversion.
            rect=shapely.segmentize(shapely.Polygon(BOX),100.)
            g=shapely.transform(rect,BACK.transform,interleaved=False)
            x,y=BACK.transform(*BOX.mean(axis=0))
            source='UTM 46S 500 m flat-ended map rectangle. ATSB Figure 65 marks AUV work on it. Deprioritised.'
        g=shapely.orient_polygons(g)
        assert g.is_valid and g.contains(shapely.Point(x,y))
        props=dict(code=code,name=name,lookup=lookup,reference_lon=round(x,7),reference_lat=round(y,7),
                   area_WGS84_km2=round(abs(GEOD.geometry_area_perimeter(g)[0])*1e-6,6),
                   interpretation=STATUS,geometry_basis=source,results=ref,attribution=CREDIT)
        yield props,g
def node(parent,key,value=None,**args):
    q=ET.SubElement(parent,key,args)
    if value is not None:q.text=str(value)
    return q
def generate():
    fc=dict(type='FeatureCollection',name='MH370 records verification',features=[])
    root=ET.Element('kml',xmlns='http://www.opengis.net/kml/2.2')
    doc=node(root,'Document')
    node(doc,'name','MH370 | Coverage verification')
    node(doc,'description',STATUS+' '+CREDIT)
    for pr,g in areas():
        print(pr['code'],g.geom_type,pr['area_WGS84_km2'],len(shapely.get_coordinates(g)))
        fc['features'].append(dict(type='Feature',properties=pr,geometry=shapely.geometry.mapping(g)))
        f=node(doc,'Placemark')
        node(f,'name',pr['code']+' | '+pr['name'])
        node(f,'description',pr['lookup']+'. '+pr['geometry_basis']+' '+STATUS+' '+CREDIT)
        style=node(f,'Style')
        line=node(style,'LineStyle')
        color='33a0ef' if pr['code']!='E' else 'c3a11c'
        node(line,'color','ff'+color);node(line,'width',2)
        node(node(style,'PolyStyle'),'color','66'+color)
        multi=node(f,'MultiGeometry')
        for part in shapely.get_parts(g):
            poly=node(multi,'Polygon')
            def ring(tag,curve):
                group=node(node(poly,tag),'LinearRing')
                node(group,'coordinates',' '.join(f'{x:.9f},{y:.9f},0'for x,y in curve.coords))
            ring('outerBoundaryIs',part.exterior)
            for h in part.interiors:ring('innerBoundaryIs',h)
    (RESULTS/'MH370-records.geojson').write_text(json.dumps(fc,separators=(',',':'))+'\n')
    ET.ElementTree(root).write(RESULTS/'MH370-records.kml',encoding='utf-8',xml_declaration=True)
if __name__=='__main__':generate()

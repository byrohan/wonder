"""Write the comparison areas to GeoJSON and KML. No site has been identified."""
from pathlib import Path
import json,argparse
from xml.etree import ElementTree as ET
import numpy as np
from shapely.geometry import Polygon,shape
from olive_core import BAKER,HOWLAND
from ship_windows import LOC,CORNERS,H,ROT

LOC={**LOC,'joint':((13,24),(20,5)),'NW83':((83,-13),(10,10)),
     'shared':((20,24),(6,1)),'ten':((22,24),(5,5)),
     'extension':((53,24),(20,5)),'second':((55,23),(20,5))}
ORDER=[
 ('joint','East corridor across chart scales','Common choice across Olive and nine regional cases under 15 survey treatments.','lane',True),
 ('extension','Straight northern extension','Extend the main strip another 40 NM towards 337 degrees. Compare with the nearby second strip.','lane',False),
 ('second','Second strip across models','Optimized separately after fixing the main corridor. Overlaps the straight extension. Use just one of them.','east',False),
 ('NW83','Northwest with revised chart','Olive model under the R381 survey registration. Compare with the northwest rim.','alt',True),
 ('ten','Ten-mile check inside the east corridor','Smaller comparison within the eastern strip. Less than 1.2 percent of modeled weight in the combined study.','east',False),
 ('shared','Common 24 square NM','Geometrical intersection only. It contains a very small fraction of the model outcomes.','east',False),
 ('core','Eastern overlap','Overlap of E16 and E32. Check NOAA sounding provenance.','east',True),
 ('mid','Eastern midpoint','Forecast steering with regional wind transfers.','east',True),
 ('adaptive','East with steering changes','Common area across 45 regional wind and steering cases.','lane',False),
 ('G2','Northwest rim','Alternative if drift informs a revised position.','alt',False),
 ('B26','Southwest of Baker','Persistent wind error control and a drift alternative.','alt',True),
 ('pairEast','East member of pair','Compared jointly with the northwest rim.','east',False),
 ('constant','Forecast corridor','Preferred relative to individual optima in nine forecast cases.','lane',False),
 ('absolute','Second forecast corridor','Maximizes the minimum absolute weight among the forecast cases in training.','lane',False),
 ('E16','E16','Earlier eastern window from the fitted wind experiment.','east',False),
 ('E32','E32','Earlier eastern window from the island and cutter experiment.','east',False),
 ('stepE','Steps toward 067°','Conditional parallel runs with restrictions on late ranges.','step',False),
 ('stepW','Steps toward 247°','Conditional parallel runs with restrictions on late ranges.','step',False)]
COLORS={'east':'07685f','lane':'b74a0b','alt':'574b94','step':'88551d'}
CAVEAT='Model comparisons only. No aircraft has been identified. Approximate local chart, unsuitable for navigation.'
LINK='https://github.com/byrohan/wonder/tree/main/find-amelia-earhart-slate'
NS='http://www.opengis.net/kml/2.2'
ET.register_namespace('',NS)
def add(where,name,val=None,**attrs):
    e=ET.SubElement(where,'{'+NS+'}'+name,**attrs)
    if val is not None:e.text=str(val)
    return e

def ll(sb):
    return (np.asarray(sb)@ROT/60+H-[360,0]).round(8).tolist()

def features():
    assert np.allclose(ll([0,0]),HOWLAND[::-1])
    for name,latlon in [('Howland',HOWLAND),('Baker',BAKER)]:
        yield dict(type='Feature',properties=dict(name=name,id=name,visible=True,description='Island reference point.'),
                   geometry=dict(type='Point',coordinates=list(latlon[::-1])))
    for key,name,note,color,on in ORDER:
        pt,w=LOC[key];x,y=ll(pt);ring=ll(CORNERS*w+pt)
        p=Polygon(ring)
        assert p.is_valid and p.exterior.is_ccw and abs(p.area*3600-4*w[0]*w[1])<.0001
        assert np.linalg.norm(np.array(p.centroid.coords[0])-[x,y])<1.e-7
        text=(f'{note} Centre {abs(y):.4f}° {"N" if y>=0 else "S"}, {abs(x):.4f}° W. '
              f'{2*w[0]} × {2*w[1]} NM, along 337° and 067°. {CAVEAT}')
        props=dict(name=name,id=key,s_nm=pt[0],b_nm=pt[1],length_nm=2*w[0],width_nm=2*w[1],
              area_sq_nm=4*w[0]*w[1],lat=y,lon=x,style=color,visible=on,description=text,source=LINK)
        yield dict(type='Feature',properties=props,geometry=dict(type='Polygon',coordinates=[ring]))

def save(prefix,rim=None):
    fs=list(features())
    if rim:
        extra=json.loads(Path(rim).read_text())['features']
        assert [f['properties']['id'] for f in extra]==['R385','rimChange','rimAlternate','R389','R389change']
        parts=extra.pop()
        from shapely.geometry import mapping
        from pyproj import Geod
        ellipsoid=Geod(ellps='WGS84')
        polygons=sorted(shape(parts['geometry']).geoms,key=lambda p:-p.area)
        assert len(polygons)==3
        for i,g in enumerate(polygons,1):
            data=parts['properties'].copy()
            data.update(id='R389part'+str(i),name=f'R389 disputed part {i} (WGS84)',
                        area_sq_nm=abs(ellipsoid.geometry_area_perimeter(g)[0])/1852**2,
                        lon=g.centroid.x,lat=g.centroid.y)
            extra.append(dict(type='Feature',geometry=mapping(g),properties=data))
        for f in extra:
            p=f['properties'];key=p['id']
            p.update(visible=False,style='alt' if key in ['R385','R389'] else 'lane' if key=='rimChange' else 'east')
            p['description']+=f" {p['area_sq_nm']:.2f} square NM. {p['source']}. {LINK}/RIM.md"
            poly=shape(f['geometry'])
            assert poly.is_valid and poly.exterior.is_ccw
        fs+=extra
    geo=Path(prefix+'.geojson')
    geo.write_text(json.dumps(dict(type='FeatureCollection',features=fs),indent=2,ensure_ascii=False)+'\n')
    g={f['properties']['id']:shape(f['geometry']) for f in json.loads(geo.read_text())['features']}
    for name in ['second','extension']:
        assert g['joint'].intersection(g[name]).area*3600<.0001
    assert abs(g['extension'].union(g['joint']).area*3600-800.)<.0001
    assert g['ten'].difference(g['joint']).area*3600<.0001
    assert g['E16'].intersection(g['E32']).symmetric_difference(g['core']).area*3600<.0001
    assert abs(g['adaptive'].intersection(g['constant']).area*3600-56.)<.0001
    sub=g['core'].intersection(g['constant']).intersection(g['adaptive']).intersection(g['joint'])
    assert sub.symmetric_difference(g['shared']).area*3600<.0001
    kml=ET.Element('{'+NS+'}kml');doc=add(kml,'Document')
    add(doc,'name','Howland | Historical survey review');add(doc,'description',CAVEAT+' '+LINK)
    for kind,col in COLORS.items():
        bgr=col[4:]+col[2:4]+col[:2]
        style=add(doc,'Style',id=kind)
        line=add(style,'LineStyle');add(line,'color','ff'+bgr);add(line,'width','2.4')
        poly=add(style,'PolyStyle');add(poly,'color','26'+bgr)
    groups={key:add(doc,'Folder') for key in ['Island references','Primary comparisons','More alternatives','Northern survey boundary']}
    for label,folder in groups.items():add(folder,'name',label)
    for f in fs:
        p=f['properties'];g=f['geometry'];ispoint=g['type']=='Point'
        group='Island references' if ispoint else ('Primary comparisons' if p['visible'] else 'More alternatives')
        if p['id'].startswith('R389') or p['id'] in ('R385','rimChange','rimAlternate'):group='Northern survey boundary'
        pm=add(groups[group],'Placemark');add(pm,'name',p['name']);add(pm,'visibility',int(p['visible']))
        add(pm,'description',p['description'])
        def append_coords(a,coords):
            add(a,'coordinates',' '.join(f'{x:.10f},{y:.10f},0' for x,y in coords))
        if ispoint:
            append_coords(add(pm,'Point'),[g['coordinates']])
        else:
            add(pm,'styleUrl','#'+p['style'])
            poly=add(pm,'Polygon');add(poly,'tessellate',1)
            for i,ring in enumerate(g['coordinates']):
                boundary=add(poly,'outerBoundaryIs' if i==0 else 'innerBoundaryIs')
                append_coords(add(boundary,'LinearRing'),ring)
    ET.indent(kml)
    ET.ElementTree(kml).write(prefix+'.kml',encoding='UTF-8',xml_declaration=True)
    marks=ET.parse(prefix+'.kml').findall('.//{*}Placemark')
    assert len(marks)==len(fs)
    lookup={e.findtext('{*}name'):e for e in marks}
    assert len(lookup)==len(fs)
    for f in fs:
        e=lookup[f['properties']['name']]
        assert e.findtext('{*}visibility')==str(int(f['properties']['visible']))
        rings=e.findall('.//{*}coordinates')
        g=f['geometry'];origin=g['coordinates']
        target=[[origin]] if g['type']=='Point' else origin
        assert len(rings)==len(target)
        for line,ref in zip(rings,target):
            coords=[list(map(float,v.split(',')[:2])) for v in line.text.split()]
            np.testing.assert_allclose(coords,ref,atol=1.e-9,rtol=0.)
    print('checked both formats,',len(fs),'features')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True)
    p.add_argument('--rim');args=p.parse_args()
    save(args.out,args.rim)

"""Source attributes of the GA 43-contact shapefile and signed reference distances."""
from pathlib import Path
import json,re,subprocess
import numpy as np
from shapely.geometry import LineString,Point
import shapefile
from pyproj import Transformer
from grid import SITES, ROOT, verify, local
GA='https://www.arcgis.com/sharing/rest/content/items/7b6fb4c4b44849cfaffcb4805513532e/data'
ARC='https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/arc7.geojson'
def public(name,url,h):
    p=ROOT/name
    ROOT.mkdir(exist_ok=True)
    if not p.exists():subprocess.run(['curl','-sfSL','--retry','2','-o',str(p),url],check=True)
    verify(p,h)
    return p
def contacts():
    p=public('contacts.zip',GA,'f51d38d89cbd9af0eb7ee7fc91cf87135de5650d50100335d15942560675ee20')
    geo=Transformer.from_crs(32745,4326,always_xy=True)
    with shapefile.Reader(str(p),encoding='latin1') as r:
        for i,f in enumerate(r.iterShapeRecords(),1):
            x,y=f.shape.points[0]
            d=f.record.as_dict()
            d.update(id=i,lonlat=geo.transform(x,y))
            assert np.hypot(x-d['EASTING'],y-d['NORTHING'])<.05
            path=d['ACOUSTIC_S']
            b=re.search(r'^\d+_(\d+[A-Z])_SSS_',path.split('\\')[-1])
            d['sourceblock']=b[1] if b else ''
            m=re.search(r'\\(\d{2})(NW|SE)([^\\]*)\\',path)
            if m:
                d['line']=int(m[1])*(1 if m[2]=='NW' else -1)
                d['extra']=m[3]
            yield d
def arc():
    p=public('arc7.geojson',ARC,'7db65a19b4450eb82ed33d859db7a6df261099b824be5e9056864a5affc30cb1')
    return np.asarray(json.loads(p.read_text())['features'][0]['geometry']['coordinates'])
def pos(xy):
    a=arc()
    a=a[(a[:,1]<-29)&(a[:,1]>-41)]
    line=LineString(np.array(local(*xy).transform(*a.T)).T)
    u=line.project(Point(0,0))
    x,y=line.interpolate(u).coords[0]
    return np.copysign(np.hypot(x,y),x)
if __name__=='__main__':
    print('R4',pos(SITES[7]))
    for f in contacts():
        if 'line' not in f:continue
        s=f['line']
        r=f['RANGE_CONT']
        q=pos(f['lonlat'])
        print(f"{f['id']:2d} {f['BLOCK_NO']} {s:3d} {q:8.1f} {r:5.1f} {q-1700*s:7.0f} {q-1700*s-r:7.0f} {q-1700*s+r:7.0f} {f['extra']}")

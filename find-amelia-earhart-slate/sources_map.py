"""Scripps source grids, WGS84 gaps and indexed lines near Howland."""
from collections import Counter
import hashlib,json
from pathlib import Path
import subprocess
from urllib.parse import urlencode
from scipy.spatial import cKDTree
from netCDF4 import Dataset
import numpy as np
from shapely.geometry import MultiLineString,box
from shapely.ops import transform
from sea import H,ROT,geo,BOXES,EARTH

SOURCE='https://topex.ucsd.edu/pub/srtm15_plus/'
NOAA='https://gis.ngdc.noaa.gov/arcgis/rest/services/web_mercator/trackline_combined_dynamic/MapServer/'
ROOT=Path('sources/seabed')
HASH={'SID_V2.7.nc':'cd4f433438e8b90697950a10f789497f4adfbaa7f70d9a4ba287cd1b68dd3172',
      'SID_V2.4.nc':'1d0c4c491de0773acf9325bb71d1e8693825aaae0b19c8c69b3147ffe4abd63a',
      'sid.txt':'5157fe1a10df0a8a2d71e0863c9a3ab1e5b85261296966dbffa6900295e8c42e'}


def source(name,url=None):
    path=ROOT/name
    if not path.exists():
        ROOT.mkdir(parents=True,exist_ok=True)
        tmp=path.with_suffix('.tmp')
        if url is None:
            url=SOURCE+('sid_filelist_metadata.txt.V2.4' if name=='sid.txt' else name)
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','--max-filesize','295000000',
                        '-fsSL','--retry','2','--retry-delay','20','--max-time','420','-o',str(tmp),url],check=True)
        tmp.replace(path)
    with path.open('rb') as f:
        if name in HASH and hashlib.file_digest(f,'sha256').hexdigest()!=HASH[name]:
            raise ValueError(name+' changed')
    return path


def coordinates():
    coords=None
    for version,axes in [('2.4',('x','y')),('2.7',('lon','lat'))]:
        with Dataset(source('SID_V'+version+'.nc')) as d:
            x,y=(d[k][:].filled(np.nan) for k in axes)
            i,j=np.searchsorted(x,[-179,-174])
            a,b=np.searchsorted(y,[-.5,3.6])
            z=d['z'][a:b,i:j]
            assert np.ma.count_masked(z)==0
            xy=np.stack(np.meshgrid(x[i:j],y[a:b]),axis=-1)
            if coords is None:
                coords=xy
                old=np.asarray(z)
            else:
                assert np.allclose(xy,coords,rtol=0,atol=1e-7)
    return coords.reshape(-1,2),old.ravel(),np.asarray(z).ravel()


def survey_lines(layer=1,wide=False):
    params=dict(geometry='-178.1,-0.1,-175.7,2.8',geometryType='esriGeometryEnvelope',
                inSR=4326,spatialRel='esriSpatialRelIntersects',where='1=1',outFields='*',
                returnGeometry='true',outSR=4326,f='json')
    if wide:params['geometry']='-178.4,-0.6,-175.5,3.1'
    prefix='extended' if wide else 'noaa'
    data=json.loads(source(f'{prefix}{layer}.json',NOAA+str(layer)+'/query?'+urlencode(params)).read_text())
    assert not data.get('exceededTransferLimit')
    print('Layer',layer,'returned',len(data['features']),'surveys')
    for f in data['features']:
        name=f['attributes']['SURVEY_ID']
        segments=[]
        for path in f['geometry']['paths']:
            p=np.array(path)
            # Retain local vertices plus the two surrounding knots. Long
            # chords are part of the index, not evidence between soundings.
            lon=p[:,0]%360
            use=np.where((lon>175)&(lon<192)&(p[:,1]>-7)&(p[:,1]<9))[0]
            if not len(use):continue
            cut=slice(max(use[0]-1,0),use[-1]+2)
            q=geo(np.c_[lon[cut],p[cut,1]],True)@ROT.T
            if len(q)>1:segments.append(q)
        if segments:yield name,MultiLineString(segments)


def scan(xy,z,old):
    sb=geo(xy+[360,0],True)@ROT.T
    tree=cKDTree(sb[z!=0])
    sources={int(i):row.split()[1] for row in source('sid.txt').read_text(errors='replace').splitlines()
             if len(row.split())>=2 and (i:=row.split()[0]).isdigit()}
    print('WGS84 point test of source cell centres')
    for k,(s,b,h) in BOXES.items():
        near=np.maximum(abs(sb-[s,b])-h,0)
        dist=np.linalg.norm(near,axis=1)
        mask=dist<=1.e-8
        print(k,'centres',mask.sum(),'changed',np.sum(z[mask]!=old[mask]),'nonzero %',round(100*np.mean(z[mask]>0),2))
        print([(int(i),sources.get(int(i),'-'),j) for i,j in Counter(old[mask]).most_common()])
        # Largest empty circle confined to each square. Check every candidate
        # in a .025 NM lattice. Min distance to boundary or nearest source
        # centre is 1-Lipschitz, giving a .018 NM bound on missed maxima.
        u=np.arange(-40*h,40*h+1)/40
        q=np.column_stack([v.ravel() for v in np.meshgrid(u,u)])
        clearance=tree.query(q+[s,b])[0]
        r=np.minimum(clearance,h-abs(q).max(1))
        j=r.argmax()
        pt=q[j]+[s,b]
        en=pt@ROT
        lng,lat,_=EARTH.fwd(H[0]-360,H[1],np.degrees(np.arctan2(*en)),np.linalg.norm(en)*1852)
        print('largest blank-centre disk radius NM',round(r[j],3),'at',pt,'lat lon',round(lat,5),round(lng,5))
        if k=='A':
            for code in [None,51634]:
                ii=np.flatnonzero(z>0 if code is None else z==code)
                w=ii[dist[ii].argmin()]
                print('nearest to A',z[w],xy[w].round(6),'edge clearance',round(dist[w],3),'NM')
    return sb


def main():
    xy,old,z=coordinates()
    sb=scan(xy,z,old)
    for layer in [1,7]:
        for name,line in survey_lines(layer):
            for k,(s,b,h) in BOXES.items():
                g=box(s-h,b-h,s+h,b+h)
                if g.distance(line)>3:continue
                lengths=[np.linalg.norm(u-v) for a in line.geoms for u,v in
                         zip(np.array(a.coords)[:-1],np.array(a.coords)[1:])
                         if g.distance(MultiLineString([[u,v]]))<3]
                print(name,k,'distance, length inside, longest nearby chord NM',
                      np.round([g.distance(line),g.intersection(line).length,max(lengths)],3))


if __name__=='__main__':
    main()

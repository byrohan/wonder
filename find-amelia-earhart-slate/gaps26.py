"""Check NOAA map services on the same squares. No aircraft detection claims."""
from urllib.parse import urlencode
import argparse,csv,hashlib,json,subprocess
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt
from shapely.geometry import Polygon,LineString
from sources_map import ROOT,ROT,H
from skyreport import coordinates
from focus import FROZEN
from seabed26 import support

SERVER='https://gis.ngdc.noaa.gov/arcgis/rest/services/'
COVER=SERVER+'bathy_gap_analysis/MapServer/export?'
TILES='https://tiles.arcgis.com/tiles/C8EMgrsFcRFL6LrL/arcgis/rest/services/'
CASES={3600:('-178.5,-0.5,-175.5,2.5',1200),2400:('-176.85,0.8,-175.85,1.8',2400)}
FILES={'gap3600.png':'3724f6a29c2d9adf4c4a1d179319bff2489f00fcc5552e6672c83e8cf0592d9f',
       'gap2400.png':'150019faf87a71bcd85cf9d6b0db9b4a0570a73ef9465f4b08a98ad777f9f5fd',
       'lines-line.json':'236885e85c3a02136e6d510110dfd376a86afda82bed9f1fa07acc0aed694d6f',
       'lines-pol.json':'5856dd36ed6085b0782e8ba5334c2273b1f7d0fd1824d247591bd02f221be671'}
FILES.update({
    'na175bath.xml':'ee727eff9faf3e68e6ad4eed432a28e0bce160e1f2c6c98c5e813e7e560a2b1e',
    'centre-foot.json':'528582a4432f52d5511c24b405b3233e22bd14475777893b76da585e58699490',
    'mb3-1015-20.png':'04f7531143772430d876fb5f2937154c918a69d59dfda5cd4db88d3fbf08a070',
    'mb3-1015-21.png':'4e4d4c327e9a0dba8d5bede1a916ec3b51b8e477657c4029977f1389f81eede0',
    'mb3-1016-20.png':'cd7598bb5cb7423fde3bdca09e060e09721f3e1ae11d835b9f53e6d619c77e8c',
    'mb3-1016-21.png':'266d8786858bfc22b7122cb830307aaab1865738301b8fb0243c6a6112bca43e',
    'mb3-1017-20.png':'f70ba90a281ddb7457c9d8d9cac41b1ef5f1b8cedb3425e0a789cbac8d10f77b',
    'mb3-1017-21.png':'266d8786858bfc22b7122cb830307aaab1865738301b8fb0243c6a6112bca43e',
})
CORE=np.array([20,28])
CORNERS=np.array([[-1,-1],[-1,1],[1,1],[1,-1]])
ZONES={**{k:(v,10) for k,v in FROZEN.items()},'core':(CORE,6),'inner':(CORE,5),'disk':((20,26),6)}


def get(name,url):
    ROOT.mkdir(exist_ok=True,parents=True)
    path=ROOT/name
    if not path.exists():
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','-fsSL','--retry','1','--max-time','90',
                        '--max-filesize','8000000','-o',str(path),url],check=True)
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    if sha!=FILES.get(name):print('live service, check version',name,sha)
    return path


def raster(n):
    coords,density=CASES[n]
    u=COVER+f'bbox={coords}&bboxSR=4326&imageSR=4326&size={n},{n}&layers=show:0,1&format=png32&transparent=true&f=image'
    with Image.open(get(f'gap{n}.png',u)) as f:
        p=np.array(f)
    assert p.shape==(n,n,4)
    mask=np.zeros(p.shape[:2],np.uint8)
    for i,rgb in [(1,[247,104,161]),(3,[122,1,119])]:mask[(p[:,:,:3]==rgb).all(2)]=i
    assert np.array_equal(mask>0,p[:,:,3]>0)
    w,_,_,top=map(float,coords.split(','))
    x=(np.arange(n)+.5)/density+w+360-H[0]
    y=top-(np.arange(n)+.5)/density-H[1]
    return mask,x*60,y*60,60./density


def local(pts):
    q=np.asarray(pts,dtype=float)
    return ((q+[360.,0.]-H)*60)@ROT.T


def archives():
    params=dict(geometry='-178.5,-0.5,-175.5,2.5',geometryType='esriGeometryEnvelope',inSR=4326,
                spatialRel='esriSpatialRelIntersects',where='1=1',outFields='SURVEY_ID',geometryPrecision=5,
                maxAllowableOffset=.001,returnGeometry='true',outSR=4326,f='json')
    for name,section,kind in [('line','web_mercator/multibeam_dynamic','paths'),('pol','multibeam_footprints','rings')]:
        path=get(f'lines-{name}.json',SERVER+section+'/MapServer/0/query?'+urlencode(params))
        data=json.loads(path.read_bytes())
        assert not data.get('exceededTransferLimit')
        out=[]
        core=Polygon(CORE+6*CORNERS)
        for row in data['features']:
            key=row['attributes']['SURVEY_ID']
            for part in row['geometry'][kind]:
                v=local(part)
                assert not np.any(np.abs(np.diff(v,axis=0))>5000)
                # Rings are checked as solid polygons, even for internal holes.
                obj=LineString(v) if name=='line' else Polygon(v)
                out.append((float(obj.distance(core)),key))
        print(name,len(data['features']),'nearest to core, NM',sorted(out)[:3])
    # A separate query on the actual centre, independent of polygon simplification.
    lat,lon=coordinates(CORE)
    params=dict(geometry=f'{lon:.6f},{lat:.6f}',geometryType='esriGeometryPoint',inSR=4326,
                spatialRel='esriSpatialRelIntersects',where='1=1',outFields='SURVEY_ID',
                returnGeometry='false',outSR=4326,f='json')
    path=get('centre-foot.json',SERVER+'multibeam_footprints/MapServer/0/query?'+urlencode(params))
    print('centre footprint IDs',[v['attributes']['SURVEY_ID'] for v in json.loads(path.read_bytes())['features']])


def tile_check():
    # Compare a separate public NOAA tiled product for the multibeam layer.
    # Tiles are in web Mercator. Count only centres within the core.
    out=[]
    mask,x,y,step=raster(2400)
    for col,row in [(c,r) for c in [20,21] for r in [1015,1016,1017]]:
        v=np.arange(256)+.5
        lon=((col+v/256)/2048)*360-180
        lat=np.rad2deg(np.arctan(np.sinh(np.pi*(1.-2*(row+v/256)/2048))))
        ll=np.stack(np.meshgrid(lon,lat),-1).reshape(-1,2)
        s=local(ll)
        use=(abs(s-CORE)<6).all(1)
        if not use.any():continue
        url=TILES+f'MB3_3857_lod11/MapServer/tile/11/{row}/{col}'
        file=get(f'mb3-{row}-{col}.png',url)
        with Image.open(file) as f:
            mb=np.asarray(f.convert('RGBA'))[:,:,3].ravel()[use]>0
        dx,dy=(s[use]@ROT).T
        test=mask[np.rint((y[0]-dy)/step).astype(int),np.rint((dx-x[0])/step).astype(int)]
        out.append(np.column_stack([mb,test==3,test>0]))
    u,v,w=np.vstack(out).T
    print('MB3 samples',len(u),'positive',u.sum(),'gap purple',v.sum(),'in both',(u&v).sum(),
           'in MB3 and any gap class',(u&w).sum())


def within(sb,pt,k,r):
    return np.linalg.norm(sb-pt,axis=1)<r if k=='disk' else (abs(sb-pt)<r).all(1)


def band():
    # Describe the strip by row medians within an isolated subregion.
    # This is a measurement of coverage. It need not equal a vessel track.
    g,x,y,step=raster(2400)
    for lower,upper in [(25,37),(26,34)]:
        xx=x[(x>=14.)&(x<=21.)]
        yy=y[(y>=lower)&(y<=upper)]
        lines=g[(y>=lower)&(y<=upper)][:,(x>=14.)&(x<=21.)]
        e,n=CORE@ROT
        for limit in (1,3):
            r=np.stack([np.percentile(xx[j>=limit],[5,50,95]) for j in lines])
            slope,c=np.polyfit(yy,r[:,1],1)
            z=slope*n+c
            print('strip',lower,upper,'cut',limit,'azimuth, east NM, lon, 90% width NM, centre offset',
                 np.round([np.degrees(np.arctan(slope)),z,H[0]-360+z/60,
                           np.median(r[:,2]-r[:,0]),e-z],5))
    # What the processed NA175 images can establish by bounding box alone.
    import xml.etree.ElementTree as tree
    file=get('na175bath.xml','https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=32722')
    data=tree.fromstring(file.read_bytes())
    dist=[]
    for f in data.findall('.//file'):
        b=f.find('.//bounds').attrib
        x1,x2,y1,y2=[float(b[z]) for z in ['west','east','south','north']]
        if x1>0:x1-=360.;x2-=360.
        area=Polygon(local([[x1,y1],[x2,y1],[x2,y2],[x1,y2]]))
        dist.append((area.distance(Polygon(CORE+6*CORNERS)),f.get('data_uid')))
    print('NA175 processed bathymetry boxes',len(dist),'closest edge NM and ID',min(dist))


def check(path):
    sb,sid,t,direct=support()
    records=[]
    for n in CASES:
        mask,x,y,step=raster(n)
        d=distance_transform_edt(mask==0)*step
        for k,(pt,r) in ZONES.items():
            ex,ey=pt@ROT
            if ex-r*1.42<x[0] or ex+r*1.42>x[-1] or ey-r*1.42<y[-1] or ey+r*1.42>y[0]:continue
            i=np.flatnonzero(abs(y-ey)<r*1.42);j=np.flatnonzero(abs(x-ex)<r*1.42)
            area=np.stack(np.meshgrid(x[j],y[i]),-1).reshape(-1,2)@ROT.T
            use=within(area,pt,k,r)
            m=mask[np.ix_(i,j)].ravel()[use]
            edge=r-(np.linalg.norm(area[use]-pt,axis=1) if k=='disk' else abs(area[use]-pt).max(1))
            rad=np.minimum(d[np.ix_(i,j)].ravel()[use],edge)
            u=area[use][rad.argmax()]
            centre=d[np.argmin(abs(y-ey)),np.argmin(abs(x-ex))]
            ind=within(sb,pt,k,r)
            xx,yy=(sb[ind]@ROT).T
            q=mask[np.rint((y[0]-yy)/step).astype(int),np.rint((xx-x[0])/step).astype(int)]
            match=(q>0)&(t[ind]==40)&(sid[ind]==0)
            records.append([k,n,step,len(m),(m==1).sum(),(m==3).sum(),np.mean(m>0),np.mean(m==3),
                  int(ind.sum()),int(match.sum()),centre,rad.max(),*u,*coordinates(u)])
            print(k,n,'percent low high any',np.round(100*np.r_[(m==1).mean(),(m==3).mean(),(m>0).mean()],3),
                  'TID40, SID0 and NOAA',match.sum(),'centre NM',round(centre,3),
                  'blank NM, sb',np.round(np.r_[rad.max(),u],3),flush=True)
    if path:
        with open(path,'w',newline='') as f:
            w=csv.writer(f);w.writerow(['name','width','step','pixels','low','high','mapped','dense','cells','otherGridGap',
                                      'nearest','radius','s','b','lat','lon'])
            w.writerows(records)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    a=p.parse_args()
    check(a.csv);archives();tile_check();band()

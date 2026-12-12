"""Derive acquisition footprints from NASA CMR. Do not treat public previews as the source images."""
from .orbit import *
from .download import total
from contacts import arc
from survey_arc import ga,closest
from grid import local,GEOD
from shapely.geometry import Polygon,Point,mapping
import shapely as sh
import numpy as np
from PIL import Image
from pyproj.enums import TransformDirection
import hashlib
from io import BytesIO
PROD={'pan':'C2497398128-CSDA','ms':'C2497404794-CSDA'}
DATES=['2014-03-29','2014-04-01']
BOX2='75,-52,110,-24'
M=local(96.1,-28.)
def ne(x,y):return M.transform(x,y)
def ll(e,n):return M.transform(e,n,direction=TransformDirection.INVERSE)
def metrics(g):
    return sh.transform(g,ne,interleaved=False)
def full(g):
    return sh.transform(g,ll,interleaved=False)
def records(mode='pan'):
    id=PROD[mode]
    a=cmr('expanded_'+id+'_outer',dict(collection_concept_id=id,temporal=DATE.replace('/',','),page_size=200,bounding_box=BOX2))
    for r in sorted(a,key=lambda r:r['time_start']):
        if r['time_start'][:10] not in DATES:continue
        assert len(r['polygons'])==1 and len(r['polygons'][0])==1
        v=np.fromstring(r['polygons'][0][0],sep=' ').reshape(-1,2)[:,::-1]
        assert np.allclose(v[0],v[-1]) and len(v)==5
        g=Polygon(v)
        assert g.is_valid
        yield r,g
def swaths(mode='pan'):
    rows=list(records(mode))
    return [sh.union_all([metrics(g)for r,g in rows if r['time_start'][:10]==date]) for date in DATES]
def fetch_previews():
    for r,g in records():
        url=next(q['href']for q in r['links']if q['href'].startswith('https://data.csdap.earthdata.nasa.gov/csdap-cumulus-prod-public/') and q['rel'].endswith('browse#'))
        yield r['id'],get('look-'+r['id']+'.jpg',url,limit=2_000_000)
def write():
    out=[];features=[];items=[]
    preview=dict(fetch_previews())
    for mode in PROD:
        for r,g in records(mode):
            sid=r['id']
            desc=dict(granule=sid,mode=mode,utc=r['time_start'],name=r['title'],strip=r['title'].split('_')[2],part=r['title'].split('_')[-1],
                    cloud_field=r.get('cloud_cover',''),area_km2=metrics(g).area*1.e-6,ref='https://cmr.earthdata.nasa.gov/search/concepts/'+sid+'.umm_json')
            if sid in preview:
                f=preview[sid]
                with Image.open(f) as img:
                    w,h=img.size
                    # Equivalent linear sampling. Browse images may be rotated or padded.
                    z=np.asarray(img.convert('L'))
                    desc.update(preview_w=w,preview_h=h,preview_m=np.sqrt(metrics(g).area/(w*h)),p50=int(np.median(z)),p98=int(np.percentile(z,98)),preview_sha=hashlib.sha256(f.read_bytes()).hexdigest())
            features.append(dict(type='Feature',properties=desc,geometry=mapping(g)))
            items.append(desc)
        a,b=swaths(mode)
        for key,g in zip(['first','second','overlap','union'],[a,b,a.intersection(b),a.union(b)]):
            raw=full(g)
            out.append(dict(mode=mode,group=key,area_km2=g.area*1.e-6,geodesic_km2=abs(GEOD.geometry_area_perimeter(sh.orient_polygons(raw))[0])*1e-6,
                      west=raw.bounds[0],south=raw.bounds[1],east=raw.bounds[2],north=raw.bounds[3],arc_km=closest(arc(),(raw.centroid.x,raw.centroid.y))/1000.))
        assert len(list(records(mode)))==20 and a.is_valid and b.is_valid
    q=pd.DataFrame(out);f=pd.DataFrame(items)
    print(q.round(3).to_string(index=False))
    print(f[f['mode']=='pan'][['utc','part','cloud_field','preview_m','p50','p98']].round(2).to_string(index=False))
    q.to_csv(R/'worldview_areas.csv',index=False,float_format='%.7f')
    f.to_csv(R/'worldview_parts.csv',index=False,float_format='%.7f')
    (R/'worldview.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features),separators=(',',':'))+'\n')
    print('total new',total(),flush=True)
if __name__=='__main__':write()

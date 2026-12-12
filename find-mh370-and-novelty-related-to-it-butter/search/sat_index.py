"""Bounded public discovery of March 2014 satellite metadata. Failed queries are not negative evidence."""
from .download import get
from .terrain_grid import R,D
import json,pandas as pd
BOX='84,-41,99,-30'
DATE='2014-03-08T00:00:00Z/2014-04-05T23:59:59Z'
USGS='https://landsatlook.usgs.gov/stac-server'
MPC='https://planetarycomputer.microsoft.com/api/stac/v1'
DLR='https://geoservice.dlr.de/eoc/ogc/stac/v1'
CMR='https://cmr.earthdata.nasa.gov/search'
ASF='https://api.daac.asf.alaska.edu/services/search/param'
def queries():
    for k,code,u in [('usgs','landsat-c2l1',USGS),('pc','landsat-c2-l2',MPC)]:
        yield k,u+'/search',dict(bbox=BOX,datetime=DATE,collections=code,limit=100)
    yield 'usgs_list',USGS+'/collections',{}
    yield 'dlr_list',DLR+'/collections',{}
    yield 'asf',ASF,dict(bbox=BOX,start=DATE.split('/')[0],end=DATE.split('/')[1],output='geojson',maxResults=500)
def probe():
    for k,url,params in queries():
        try:
            path=get('sat_'+k+'.json',url,limit=6_000_000,params=params,timeout=14)
            res=json.loads(path.read_bytes())
            items=res.get('features',res.get('collections',res.get('feed',{}).get('entry',[])))
            print(k,len(items),[i.get('id','?')for i in items[:3]],res.get('context'),flush=True)
            if '_list' in k:
                print([i['id'] for i in items if any(x in i['id'].lower()for x in ['ls','ts','land','sar','ter','tdx','radar'])][:26],flush=True)
        except Exception as e:print(k,type(e).__name__,str(e)[:86],flush=True)
if __name__=='__main__':probe()

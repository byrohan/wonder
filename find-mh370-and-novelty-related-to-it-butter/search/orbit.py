"""Query public metadata only. Validate coverage using land and global hits."""
from .sat_index import *
from .download import NET
from pathlib import Path
import time
SATS=['WorldView-2','WorldView-1','GeoEye-1','QuickBird-2','SPOT-6','PLEIADES-1A','PLEIADES-1B','RADARSAT-2','TerraSAR-X','KOMPSAT-2','KOMPSAT-3','FORMOSAT-2','RapidEye','IKONOS-2']
def query(k,url,params,limit=4_000_000):
    p=get(k+'.json',url,limit=limit,params=params,timeout=16)
    return json.loads(p.read_bytes())
def cmr(k,params):
    return query(k,CMR+'/granules.json',params)['feed']['entry']
def test():
    for key,code,url in [('usgs','landsat-c2l1',USGS),('pc','landsat-c2-l2',MPC)]:
        for check,bbox in [('ocean',BOX),('land','114,-33,117,-30')]:
            p=query('sat_'+key+(''if check=='ocean'else '_land'),url+'/search',dict(bbox=bbox,datetime=DATE,collections=code,limit=100))
            print(key,check,len(p['features']),p.get('numberMatched'),flush=True)
    found=[]
    for sat in SATS:
        try:
            a=query('cmr_list_'+sat,CMR+'/collections.json',dict(platform=sat,bounding_box=BOX,temporal=DATE.replace('/',','),page_size=50))['feed']['entry']
        except Exception as err:
            print(sat,type(err).__name__,flush=True);continue
        print(sat,len(a),flush=True)
        for e in a:
            id=e['id'];name=e['short_name']
            hit=dict(platform=sat,id=id,name=name)
            try:
                for key,par in [('ocean',dict(bounding_box=BOX,temporal=DATE.replace('/',','),page_size=200)),('world',dict(temporal=DATE.replace('/',','),page_size=1)),('ever',dict(page_size=1))]:
                    rows=cmr('case_'+id+'_'+key,dict(collection_concept_id=id,**par))
                    hit[key]=len(rows)
                    if rows:
                        if key=='ocean':print(id,len(rows),rows[0].get('title','?'),flush=True)
                        else:break
            except Exception as ex:hit['error']=type(ex).__name__
            print(' ',list(hit.values())[1:],flush=True)
            found.append(hit)
    pd.DataFrame(found).to_csv(R/'metadata.csv',index=False)
if __name__=='__main__':test()

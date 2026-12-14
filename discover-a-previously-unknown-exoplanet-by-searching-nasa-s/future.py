"""SPOC observation lookup, Kepler ephemeris extrapolation, fixed TESS tests."""
from archive import *
from urllib.parse import urlencode
import json
def caom(ids):
    req={'service':'Mast.Caom.Filtered','params':{'columns':'obs_id,target_name,sequence_number,dataURL,provenance_name,t_exptime',
            'filters':[dict(paramName='target_name',values=list(map(str,ids))),dict(paramName='obs_collection',values=['TESS'])]},
            'format':'json','pagesize':500,'page':1}
    response=json.loads(get('https://mast.stsci.edu/api/v0/invoke?'+urlencode({'request':json.dumps(req,separators=(',',':'))})))
    if response.get('status')!='COMPLETE':raise ValueError('MAST catalog not ready')
    return response['data']

def fetch_tess(ids):
    folder=D/'tess';folder.mkdir(exist_ok=True)
    for r in caom(ids):
        if r['t_exptime']!=120 or not r['dataURL'].endswith('_lc.fits'):continue
        file=folder/r['dataURL'].split('/')[-1]
        if file.exists():continue
        print(r['sequence_number'],r['target_name'],file.name,flush=True)
        raw=get('https://mast.stsci.edu/api/v0.1/Download/file?uri='+r['dataURL'])
        with fits.open(io.BytesIO(raw)) as f:
            assert int(f[0].header['TICID'])==int(r['target_name'])
        file.write_bytes(raw)
        time.sleep(1.)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('tics',type=int,nargs='+')
    fetch_tess(ap.parse_args().tics)

"""Independent re-extraction from quarterly Kepler long-cadence SAP products."""
from archive import D,get,fits,np,time,io,argparse,Path
import xml.etree.ElementTree as ET
ROOT='https://stpubdata.s3.amazonaws.com/'
def keys(k,kind='lightcurves'):
    kk=f'{k:09d}'
    prefix=f'kepler/public/{kind}/{kk[:4]}/{kk}/'
    raw=get(ROOT+'?list-type=2&prefix='+prefix)
    return sorted(e.text for e in ET.fromstring(raw).iterfind('.//{*}Key') if e.text.endswith(('_llc.fits','_lpd-targ.fits.gz')))

def retrieve(k):
    folder=D/'quarter';folder.mkdir(exist_ok=True)
    dest=folder/f'{k}.npz'
    if dest.exists():return
    files=keys(k)
    data=[]
    assert files
    for name in files:
        time.sleep(.55)
        with fits.open(io.BytesIO(get(ROOT+name))) as f:
            assert f[0].header['KEPLERID']==k
            q=int(f[0].header['QUARTER'])
            a=f[1].data
            print(k,q,len(a),flush=True)
            cut=np.isfinite(a['TIME'])
            data.append(dict(time=a['TIME'][cut],sap=a['SAP_FLUX'][cut],pdc=a['PDCSAP_FLUX'][cut],
                       err=a['SAP_FLUX_ERR'][cut],quality=a['SAP_QUALITY'][cut],x=a['MOM_CENTR1'][cut],
                       y=a['MOM_CENTR2'][cut],cad=a['CADENCENO'][cut],q=np.full(cut.sum(),q),
                       crowd=np.full(cut.sum(),f[1].header.get('CROWDSAP',np.nan))))
    np.savez(dest,**{key:np.concatenate([r[key] for r in data]) for key in data[0]},files=files)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='+',type=int)
    for k in ap.parse_args().ids:retrieve(k)

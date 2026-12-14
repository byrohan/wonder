"""Alternate cadence check. Short- and long-cadence Kepler share exposures."""
from quarters import *
def short(k):
    path=D/'short'/str(k)
    path.mkdir(parents=True,exist_ok=True)
    kk=f'{k:09d}'
    prefix=f'kepler/public/lightcurves/{kk[:4]}/{kk}/'
    raw=get(ROOT+'?list-type=2&prefix='+prefix)
    urls=[e.text for e in ET.fromstring(raw).iterfind('.//{*}Key') if e.text.endswith('_slc.fits')]
    for url in urls:
        dest=path/url.split('/')[-1]
        if dest.exists():continue
        data=get(ROOT+url)
        with fits.open(io.BytesIO(data)) as f:
            assert f[0].header['KEPLERID']==k
            print(k,f[0].header['QUARTER'],len(f[1].data),url,flush=True)
        dest.write_bytes(data)
        time.sleep(.8)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='+',type=int)
    for k in ap.parse_args().ids:short(k)

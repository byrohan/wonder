"""Survey input. Retrieve only DR25 DV extension 1 via HTTPS Range requests."""
import csv, time, io, subprocess, argparse, warnings, hashlib
from collections import Counter, defaultdict
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import numpy as np
from astropy.io import fits

D=Path('data')
D.mkdir(exist_ok=True)
TAP='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query='
SOURCES={'koi':TAP+'select+*+from+cumulative&format=csv',
 'tces':TAP+'select+kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth,tce_model_snr+from+q1_q17_dr25_tce&format=csv',
 'arch':'https://kona.ubishops.ca/architecture/KeplerARCH_20231117.csv'}
def get(url, byte_range=None):
    args=['curl','--max-time','100','--retry','2','-fsSL','--proto','=https']
    if byte_range: args+=['--range',byte_range]
    return subprocess.check_output(args+[url])

@lru_cache(None)
def rows(k):
    p=D/k
    if not p.exists(): p.write_bytes(get(SOURCES[k]))
    with p.open() as f: return list(csv.DictReader(f))

def num(x, default=np.nan):
    try:
        y=float(x)
        return y if np.isfinite(y) else default
    except (ValueError,TypeError):return default

@lru_cache(None)
def groups():
    g=defaultdict(lambda:defaultdict(list))
    for k in SOURCES:
        for r in rows(k): g[int(r['KIC' if k=='arch' else 'kepid'])][k].append(r)
    return g

def selection():
    rank=[]
    for k,g in groups().items():
        good=[r for r in g['koi'] if r['koi_disposition']!='FALSE POSITIVE']
        if len(good)<2 or not g['tces']:continue
        # More known planets and smaller stars first. All eligible multis included.
        r=good[0]
        rank.append((-len(good),num(r['koi_srad'],2)*10**(.1*(num(r['koi_kepmag'],16)-12)),k))
    return [k for _,_,k in sorted(rank)]

def url(k):
    kk=f'{k:09d}'
    return f'https://archive.stsci.edu/missions/kepler/dv_files/{kk[:4]}/{kk}/kplr{kk}-20160128150956_dvt.fits'

def fetch(k):
    path=D/f'{k}.npz'
    if path.exists():return
    start=time.monotonic()
    try:
        raw=get(url(k),'0-3167999')
        # The response also contains a few padding blocks beyond the first table.
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='File may have been truncated.*')
            with fits.open(io.BytesIO(raw),lazy_load_hdus=True) as hd:
                assert int(hd[0].header['KEPLERID'])==k
                h=hd[1]
                assert len(raw)>=h.fileinfo()['datLoc']+h.fileinfo()['datSpan']
                # The archive includes CHECKSUM without DATASUM. Verify the full raw HDU.
                info=h.fileinfo()
                chunk=raw[info['hdrLoc']:info['datLoc']+info['datSpan']]
                total=int(np.frombuffer(chunk, '>u4').sum(dtype=np.uint64))
                while total>>32: total=(total & 0xffffffff)+(total>>32)
                if total!=0xffffffff:raise ValueError("FITS checksum mismatch")
                tab=h.data
                values={x:tab[x].astype('f8' if x=='TIME' else 'f4') for x in
                        ('TIME','LC_INIT','LC_INIT_ERR','LC_DETREND','MODEL_INIT')}
                assert 0 < np.isfinite(values['LC_INIT']).sum()
                np.savez(path.with_suffix('.tmp.npz'),sha256=hashlib.sha256(raw).hexdigest(),**values)
                path.with_suffix('.tmp.npz').replace(path)
        print(k,'ok',round(time.monotonic()-start,1),flush=True)
    except Exception as e:
        print(k,'ERROR',repr(e)[:240],flush=True)
        time.sleep(3)
    finally:time.sleep(max(.25,1.5-(time.monotonic()-start)))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int)
    ap.add_argument('--ids',nargs='+',type=int)
    ap.add_argument('--jobs',type=int,default=2,choices=(1,2))
    a=ap.parse_args()
    ks=a.ids or selection()[:a.n]
    print('targets',len(ks),ks[:10],flush=True)
    with ThreadPoolExecutor(a.jobs) as pool:list(pool.map(fetch,ks))

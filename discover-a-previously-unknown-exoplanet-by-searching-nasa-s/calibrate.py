"""Maximum peak calibration over the entire spectral scan on the target star.

Randomized scores are conditional on this star and are not survey-wide FAPs.
"""
from spectral import *

@lru_cache(None)
def filtered(k):
    return spectrum(clean(k))

def realization(item):
    k,idx=item
    root=D/f'null{k}'
    root.mkdir(exist_ok=True)
    dest=root/f'{idx}.json'
    if dest.exists():return
    st=time.monotonic()
    t,y,s,val=filtered(k)
    rng=np.random.default_rng(820113+idx)
    if idx%2:
        # Move time origin of each 27-day block independently, preserving all within-block structure.
        b=blocks(t)[0]
        t=t+rng.uniform(-1.,1.,b.max()+1)[b]
        assert np.min(t)>TREF
        method='timing'
    else:
        # Preserve the window function and short-term covariance, randomize dip signs.
        b=np.arange(len(t))//128
        y=y*rng.choice([-1.,1.],b.max()+1)[b]
        method='signs'
    rows=scan(k,(t,y,s,val),.9,125,.235)
    peak=max(r[3] for r in rows if r[-1]==1)
    inverse=max(r[3] for r in rows if r[-1]==-1)
    dest.write_text(json.dumps(dict(seed=820113+idx,method=method,peak=peak,inverse=inverse)))
    print(k,idx,method,round(peak,4),round(inverse,4),round(time.monotonic()-st,1),flush=True)

def summary(k,n):
    rows=[json.loads(f.read_text()) for f in (D/f'null{k}').glob('*.json') if int(f.stem)<n]
    threshold=json.loads((D/'spectral'/f'{k}.json').read_text())[0]['grid']
    print(k,'threshold',threshold)
    for method in ['timing','signs']:
        a=np.array([r['peak'] for r in rows if r['method']==method])
        if len(a):print(method,len(a),np.percentile(a,[50,90,99,100]),'exceedances',np.sum(a>=threshold))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('k',type=int)
    ap.add_argument('--n',type=int,default=512)
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--summary',action='store_true')
    a=ap.parse_args()
    if not a.summary:
        with ProcessPoolExecutor(a.jobs) as pool:list(pool.map(realization,[(a.k,i) for i in range(a.n)]))
    summary(a.k,a.n)

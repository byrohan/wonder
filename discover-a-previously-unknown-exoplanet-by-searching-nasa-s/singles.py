"""Extension to stars with a single small, credible cataloged planet or candidate."""
from spectral import *
def single_ids():
    ids=[]
    for k,g in groups().items():
        good=[r for r in g['koi'] if r['koi_disposition']!='FALSE POSITIVE']
        if len(good)!=1 or not g['tces']:continue
        r=good[0]
        if (num(r['koi_srad'])<1.15 and num(r['koi_prad'])<3.5 and num(r['koi_period'])>5
            and num(r['koi_kepmag'])<15.7 and num(r['koi_score'],1)>.7):
            ids.append((num(r['koi_srad'])*10**(.1*(num(r['koi_kepmag'])-12)),k))
    return [k for score,k in sorted(ids)]

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--fetch',action='store_true')
    ap.add_argument('--jobs',type=int,default=5)
    ap.add_argument('--n',type=int)
    a=ap.parse_args()
    ids=single_ids()[:a.n]
    print('single-planet sample',len(ids),flush=True)
    if a.fetch:
        with ThreadPoolExecutor(2) as pool:list(pool.map(fetch,ids))
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            list(pool.map(partial(run_one,folder='singles'),[k for k in ids if (D/f'{k}.npz').exists()]))

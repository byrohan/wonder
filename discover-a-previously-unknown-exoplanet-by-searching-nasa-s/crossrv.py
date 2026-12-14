"""Cross-predict oscillations from HARPS to CORALIE and vice versa."""
from velocities import *

def combined(*samples):
    return Record(*(np.concatenate(x) for x in zip(*samples)))

def trend(a):
    return ((a.t-a.t.mean())/np.ptp(a.t))**2

def forecast(a,solution,quad=True):
    """Apply a fixed phase from a different instrument, allowing separate offsets and trend."""
    f=1/solution['period']
    q,z,w=whiten(a,extra=trend(a) if quad else None)
    v=np.cos(2*np.pi*(f*(a.t-55000.)-solution['phase']))*w
    v-=q@(q.T@v)
    coef=v@z/(v@v)
    delta=z-v*coef
    dof=len(v)-q.shape[1]-1
    err=np.sqrt(max(1,delta@delta/dof)/(v@v))
    return dict(predicted=solution['amp'],measured=coef,se=err,t=coef/err,one_sided_p=stats.t.sf(coef/err,dof),
                fixed_dchi2=z@z-(z-v*solution['amp'])@(z-v*solution['amp']))

def pair(entry):
    name,h,c=entry
    table=[]
    for label,a,b in [('HARPS',h,c),('CORALIE',c,h)]:
        for j,sol in enumerate(peaks(a,n=5,pmin=2.05,pmax=min(3500,.55*np.ptp(a.t)),extra=trend(a))):
            row=forecast(b,sol)
            second=forecast(b,sol,False)
            table.append(dict(name=name,train=label,rank=j+1,n_train=len(a.t),n_test=len(b.t),
                period=sol['period'],phase=sol['phase'],rms=sol['rms'],postrms=sol['postrms'],
                grid_p=sol['grid_p'],min_diagnostic=min(sol[x] for x in ['bis','fwhm','contrast','berv']),
                **row,linear_t=second['t']))
    return table

def samples():
    d,meta=all_harps()
    c=all_cor()
    lookup={x['name']:x['HARPS'] for x in csv.DictReader((E/'rank.csv').open())}
    lookup['HD102117']=next(k for k in d if compact(k)=='HD102117')
    for name in Path('stars.txt').read_text().split():
        if not c.get(name) or name not in lookup or not d.get(lookup[name]):continue
        h=nightly(d[lookup[name]]);obs=nightly(c[name])
        if min(len(h.t),len(obs.t))<15:continue
        yield name,h,obs

def cross(jobs=3):
    data=list(samples())
    with ProcessPoolExecutor(jobs) as pool:
        rows=[r for res in pool.map(pair,data) for r in res]
    with (E/'prediction.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys())
        wr.writeheader();wr.writerows(rows)
    print('crossmatched',len(data),'predictions',len(rows))
    # Detection gates used for descriptive triage only.
    def clean(r):
        return r['grid_p']<.05 and r['min_diagnostic']>.001 and r['predicted']<150 and r['postrms']<60
    good=[r for r in rows if clean(r)]
    print('passing source filters',len(good))
    for r in sorted(good,key=lambda x:-x['t'])[:16]:
        print(r['name'],r['train'],r['rank'],*[round(float(r[col]),3) for col in ['period','predicted','measured','se','t','linear_t','grid_p','min_diagnostic','fixed_dchi2']])
if __name__=='__main__':cross()

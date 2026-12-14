"""Offset- and trend-marginalized sinusoid search with activity diagnostics."""
from eso import *
from scipy import stats
from scipy.spatial import cKDTree
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import argparse
from collections import namedtuple
from types import SimpleNamespace
Record=namedtuple('Record','t rv sigma bis fwhm contrast berv inst')
def nightly(rows):
    groups=defaultdict(list)
    for r in rows:
        if np.isfinite(r.t+r.rv+r.sigma+r.bis+r.fwhm+r.contrast+r.berv) and r.sigma>0:
            groups[r.inst,int(r.t)].append(r)
    data=[]
    for (inst,night),g in groups.items():
        vals=np.array([r[:-1] for r in g])
        # Median within night; do not let high-cadence nights dominate.
        row=np.median(vals,axis=0)
        row[2]=np.hypot(row[2],1.5 if inst[0]=='H' else 6)
        data.append((*row,inst))
    if not data:return None
    data.sort()
    a=Record(*[np.array(v) for v in zip(*data)])
    keep=np.zeros(len(a.t),bool)
    for inst in np.unique(a.inst):
        ix=a.inst==inst
        if ix.sum()<4:continue
        center=np.median(a.rv[ix])
        s=max(1.4826*np.median(abs(a.rv[ix]-center)),np.median(a.sigma[ix]))
        keep|=ix&(abs(a.rv-center)<max(40,8*s))
    return sub(a,keep)

def sub(a,keep):
    return Record(*[v[keep] for v in a])

@lru_cache(None)
def all_harps():
    d=defaultdict(list);meta={}
    for r in csv.DictReader(harps().open()):
        name=r['main_id_simbad']
        if not name or r['ins_mode']!='HAM' or num(r['drs_snr'],0)<15:continue
        t=num(r['drs_bjd'])-2400000
        s=1000*num(r['drs_ccf_noise'])
        if not 0<s<25:continue
        inst=('H0' if t<57174 else 'H1')+r['drs_mask']
        d[name].append(Record(t,1000*num(r['drs_ccf_rvc']),s,1000*num(r['drs_bis_span']),
                              1000*num(r['drs_ccf_fwhm']),num(r['drs_ccf_contrast']),num(r['drs_berv']),inst))
        meta[name]=(num(r['ra_simbad']),num(r['dec_simbad']),r['tel_object'],r['sp_type_simbad'])
    return d,meta

def all_cor():
    d=defaultdict(list)
    for line in (E/'headers.jsonl').read_text().splitlines():
        r=json.loads(line)
        if r['SCIRED CHECK']!='1' or r['SCIRED DRIFT CHECK']!='1':continue
        t=num(r['BJD'])-2400000
        s=1000*num(r['CCF RV ERROR'])
        if not 0<s<45:continue
        inst=('C0' if t<54220 else 'C1' if t<56970 else 'C2')+r['CCF MASK']
        d[r['target_name']].append(Record(t,1000*num(r['CCF RV']),s,1000*num(r['CCF BIS SPAN']),
                       1000*num(r['CCF FWHM']),num(r['CCF CONTRAST']),num(r['BERV']),inst))
    return d

def design(a,trend=True):
    cols=[(a.inst==k).astype(float) for k in np.unique(a.inst)]
    if trend:cols.append((a.t-a.t.mean())/np.ptp(a.t))
    return np.array(cols).T

def whiten(a,trend=True,field='rv',extra=None):
    X=design(a,trend)
    if extra is not None:X=np.column_stack((X,extra))
    w=1./a.sigma
    y=getattr(a,field)*w
    q,_=np.linalg.qr(X*w[:,None])
    z=y-q@(q.T@y)
    return q,z,w

def periodogram(a,f,trend=True,field='rv',extra=None):
    """Least squares improvement over the base model at each trial frequency."""
    q,z,w=whiten(a,trend,field,extra)
    energy=z@z
    power=np.zeros(len(f))
    for start in range(0,len(f),1536):
        sl=slice(start,start+1536)
        arg=(a.t-55000.)[:,None]*(2*np.pi*f[sl])
        c=np.cos(arg)*w[:,None];s=np.sin(arg)*w[:,None]
        c-=q@(q.T@c);s-=q@(q.T@s)
        cc=np.einsum('ij,ij->j',c,c);ss=np.einsum('ij,ij->j',s,s);cs=np.einsum('ij,ij->j',s,c)
        yc=z@c;ys=z@s
        power[sl]=(yc*yc*ss+ys*ys*cc-2*yc*ys*cs)/np.maximum(cc*ss-cs**2,1e-30)/max(energy,1e-25)
    return power

def at(a,f,trend=True,field='rv',extra=None):
    q,z,w=whiten(a,trend,field,extra)
    phi=2*np.pi*f*(a.t-55000.)
    Y=np.column_stack([np.cos(phi),np.sin(phi)])*w[:,None]
    Y-=q@(q.T@Y)
    coeff=np.linalg.lstsq(Y,z,rcond=None)[0]
    pred=Y@coeff
    dof=len(z)-q.shape[1]-2
    den=(z@z)
    power=np.clip(pred@pred/max(den,1.e-30),0,1)
    pval=(1-power)**(max(1,dof)/2)
    return dict(amp=np.linalg.norm(coeff),phase=np.arctan2(coeff[1],coeff[0])/(2*np.pi),power=power,single_p=pval,
                rms=np.sqrt(den/(w@w)),postrms=np.sqrt((z-pred)@(z-pred)/(w@w)),dof=dof)

def grid_rv(a,pmin=2.05,pmax=5000,oversample=7):
    span=np.ptp(a.t)
    return np.arange(1/min(span*.83,pmax),1/pmin,1/(span*oversample))

def peaks(a,n=5,pmin=2.05,pmax=5000,extra=None):
    f=grid_rv(a,pmin,pmax)
    if not len(f):return []
    v=periodogram(a,f,extra=extra)
    out=[]
    span=np.ptp(a.t)
    for _ in range(n):
        j=np.argmax(v)
        if v[j]<=0:break
        freq=f[j]+np.linspace(-.085,.085,35)/span
        freq=freq[(freq>0)&(freq<=1/pmin)]
        best=freq[np.argmax(periodogram(a,freq,extra=extra))]
        row=at(a,best,extra=extra)
        # Conservative over this sampled grid up to the local refinement; descriptive only.
        row.update(period=1/best,grid_p=min(1,row['single_p']*len(f)))
        for fld in ['bis','fwhm','contrast','berv']:
            row[fld]=at(a,best,field=fld,extra=extra)['single_p']
        out.append(row)
        v[abs(f-best)<1./span]=0
    return out

def summary(item):
    name,a,meta,known=item
    if a is None or len(a.t)<30 or np.ptp(a.t)<120:return []
    out=[]
    for i,x in enumerate(peaks(a)):
        out.append(dict(name=name,alias=meta[2],type=meta[3],known=known,rank=i+1,n=len(a.t),baseline=int(np.ptp(a.t)),**x))
    return out

def run(jobs):
    d,meta=all_harps()
    host_rows=list(csv.DictReader((E/'planets.csv').open()))
    coord=np.array([(num(r['ra']),num(r['dec'])) for r in host_rows])
    coords=cKDTree(sky(*coord.T))
    items=[]
    for name,rows in sorted(d.items()):
        if len(rows)<30:continue
        m=meta[name]
        if not np.isfinite(sum(m[:2])):continue
        sep,idx=coords.query(sky(*m[:2]))
        known=host_rows[idx]['hostname'] if sep*206265<45 else ''
        items.append((name,nightly(rows),m,known))
    with ProcessPoolExecutor(jobs) as pool:
        result=[x for row in pool.map(summary,items) for x in row]
    with (E/'harps_scan.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=result[0].keys())
        writer.writeheader();writer.writerows(result)
    print(len({r['name'] for r in result}),'HARPS stars',len(result),'peaks')

def top(n):
    data=list(csv.DictReader((E/'harps_scan.csv').open()))
    print('HARPS standalone peaks, no catalog match within 45 arcsec, limited activity, K < 300 m/s')
    for r in sorted([x for x in data if not x['known'] and num(x['amp'])<300 and x['rank']=='1' and
                   min(num(x[k]) for k in ['bis','fwhm','contrast','berv'])>.001],key=lambda x:num(x['grid_p']))[:n]:
        print(compact(r['name']),r['alias'],r['type'],r['n'],round(num(r['period']),4),round(num(r['amp']),2),
            round(num(r['rms']),2),round(num(r['postrms']),2),'%.1e'%num(r['grid_p']))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--top',type=int,default=15)
    ap.add_argument('--run',action='store_true')
    args=ap.parse_args()
    if args.run:run(args.jobs)
    top(args.top)

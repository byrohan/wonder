"""Public DACE re-reductions of HARPS and opportunities for out-of-time prediction."""
from crossrv import *
from urllib.parse import quote,urlencode
DACE=E/'dace'
DACE.mkdir(exist_ok=True)
def select():
    late=tap('late','obs',"SELECT dp_id,target_name,t_min,snr,s_ra,s_dec FROM ivoa.ObsCore WHERE instrument_name='HARPS' AND t_min>60000 AND dataproduct_type='spectrum'")
    d,m=all_harps()
    top=[x for x in csv.DictReader((E/'harps_scan.csv').open()) if not x['known'] and x['rank']=='1']
    names=[x['name'] for x in top]
    tree=cKDTree(sky(*np.array([m[n][:2] for n in names]).T))
    rows=list(csv.DictReader(late.open()))
    sep,ix=tree.query(sky(*np.array([(num(r['s_ra']),num(r['s_dec'])) for r in rows]).T))
    times=defaultdict(set)
    last={n:max(y.t for y in d[n]) for n in names}
    for r,ds,i in zip(rows,sep,ix):
        n=names[i]
        if ds*206265<25 and num(r['t_min'])>last[n]+1:times[n].add(int(num(r['t_min'])))
    picks=[x for x in top if abs(num(x['amp']))<50 and num(x['rms'])<35 and num(x['grid_p'])<.02
           and min(num(x[k]) for k in ('bis','fwhm','contrast','berv'))>.001]
    order=sorted({x['name'] for x in picks}|{n for n in names if len(times[n])>=8}|{next(n for n in names if compact(n)=='HD17970')})
    return order

def file_for(name):
    return DACE/(compact(name)+'.json')

def obtain(name):
    p=file_for(name)
    if p.exists():return
    target=' '.join(name.split())
    filters={'is_latest_drs':{'is':True}}
    url='https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/'+quote(target,safe='')+'/timeseries/radial-velocities?'+urlencode(dict(limit='10000',filters=json.dumps(filters,separators=(',',':')),sort='{}'))
    raw=subprocess.check_output(['curl','-fsS','--compressed','--max-time','70','-H','Accept: application/json',url])
    data=json.loads(raw)
    sub={v['variableName']:next((x for key,x in v.items() if key.endswith('Values')),[]) for v in data.get('parameters',[])}
    keys='rjd rv rv_err instrument_name instrument_group source_product_file_ext ccf_mask ccf_bispan ccf_contrast ccf_fwhm cal_berv drs_qc spectro_halpha spectro_rhk'.split()
    p.write_text(json.dumps({k:sub.get(k,[]) for k in keys}))
    print(name,len(sub.get('rjd',[])),flush=True)

def getall():
    errors=0
    for name in select():
        if file_for(name).exists():continue
        try:obtain(name);errors=0
        except Exception as exc:
            print(name,'skipped',type(exc).__name__,flush=True);errors+=1
            time.sleep(4)
            if errors>4:raise
        time.sleep(2.)

if __name__=='__main__':getall()

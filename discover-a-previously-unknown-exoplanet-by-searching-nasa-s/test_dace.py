"""Check whether HARPS periods predict independent public spectroscopy."""
from more_rv import *
from collections import defaultdict
def rows_dace(name):
    p=file_for(name)
    if not p.exists():return {}
    raw=json.loads(p.read_text())
    return [{k:values[i] for k,values in raw.items() if len(values)>i} for i in range(len(raw.get('rjd',[])))]

def alt(name,last):
    rows=rows_dace(name)
    groups=defaultdict(list)
    for r in rows:
        inst=r.get('instrument_name','')
        group=r.get('instrument_group','')
        if not inst:continue
        ext=r['source_product_file_ext']
        if not r['drs_qc'] or not 0<num(r['rv_err'])<20:continue
        rv=num(r['rv']);t=num(r['rjd'])
        if not np.isfinite(t+rv):continue
        if group=='HARPS':
            if ext not in ('POSTDRS_TELL_CORR_A','POSTDRS_A'):continue
            series='later' if t>last+1 else 'overlap'
        else:series='other'
        groups[series,group,inst,ext].append(r)
    result=defaultdict(list)
    # One pipeline per instrument. Prefer the post-processed, telluric-corrected velocities.
    labels=sorted(set(key[:3] for key in groups))
    for series,group,inst in labels:
        choices=[(ext,rr) for (a,b,c,ext),rr in groups.items() if (a,b,c)==(series,group,inst)]
        if inst=='HIRES' and any(a==series and c.startswith('HIRES-') for a,b,c in labels):continue
        ext,subset=max(choices,key=lambda x:('TELL_CORR' in x[0],len(x[1])))
        for r in subset:
            # Non-HARPS archive series often lack diagnostics. These zeros are
            # placeholders never used as activity evidence in test samples.
            code='H'+inst+'_'+r['ccf_mask'] if r.get('ccf_mask') else 'H'+inst
            result[series].append(Record(num(r['rjd']),num(r['rv']),num(r['rv_err']),num(r.get('ccf_bispan'),0),
                num(r.get('ccf_fwhm'),0),num(r.get('ccf_contrast'),0),num(r.get('cal_berv'),0),code))
    return {key:nightly(rows) for key,rows in result.items() if rows}

def predict():
    d,m=all_harps()
    data=list(csv.DictReader((E/'harps_scan.csv').open()))
    groups=defaultdict(list)
    for row in data:groups[row['name']].append(row)
    results=[]
    for name,solutions in groups.items():
        if not file_for(name).exists():continue
        test=alt(name,max(x.t for x in d[name]))
        for key,b in test.items():
            if b is None or len(b.t)<12 or np.ptp(b.t)<65:continue
            for s in solutions:
                model={k:num(s[k]) for k in ('period','phase','amp')}
                f=forecast(b,model,False)
                q=forecast(b,model,True)
                results.append(dict(name=name,series=key,n=len(b.t),train_n=s['n'],instruments='/'.join(sorted(set(b.inst))),rank=s['rank'],
                    period=model['period'],original_p=num(s['grid_p']),activity_min=min(num(s[k]) for k in ('bis','fwhm','contrast','berv')),
                    **f,quad_t=q['t']))
    if not results:print('no matches');return
    with (E/'dace_test.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=results[0].keys(),lineterminator='\n')
        wr.writeheader();wr.writerows(results)
    print('Stars per series',Counter(r['series'] for r in results if r['rank']=='1'))
    for r in sorted([r for r in results if r['series']!='overlap'],key=lambda x:-x['t'])[:12]:
        print(r['name'],r['series'],r['n'],r['rank'],*[round(float(r[x]),4) for x in ('period','original_p','activity_min','predicted','measured','se','t','quad_t')])
if __name__=='__main__':predict()

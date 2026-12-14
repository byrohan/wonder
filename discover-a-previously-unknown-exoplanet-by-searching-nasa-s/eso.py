"""Public ESO catalogs and selected CORALIE Phase 3 product headers."""
from archive import D,num
import csv,subprocess,time,html,re,sys,os,json
from urllib.parse import urlencode
from collections import defaultdict,Counter
import numpy as np
from pathlib import Path
E=D/'eso'
E.mkdir(exist_ok=True)
H='adp_dpid,main_id_simbad,tel_object,ra_simbad,dec_simbad,drs_bjd,drs_snr,drs_berv,drs_mask,drs_ccf_rvc,drs_dvrms,drs_ccf_noise,drs_ccf_contrast,drs_ccf_fwhm,drs_bis_span,ins_mode,sp_type_simbad'
def tap(name,service,query):
    p=E/(name+'.csv')
    if p.exists():return p
    url=f'https://archive.eso.org/tap_{service}/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=400000,QUERY=query))
    subprocess.run(['curl','-fsSL','--compressed','--max-time','350','--retry','2',url,'-o',str(p)+'.part'],check=True)
    Path(str(p)+'.part').replace(p)
    return p

def harps():
    return tap('harps','cat','SELECT '+H+' FROM safcat.HARPS_RVCAT_V1 WHERE drs_ccf_rvc IS NOT NULL')
def coralie():
    return tap('coralie','obs',"SELECT dp_id,target_name,t_min,snr,s_ra,s_dec,t_exptime FROM ivoa.ObsCore WHERE instrument_name='CORALIE'")

if __name__=='__main__' and sys.argv[1]=='tap':
    print(coralie(),harps())

def compact(s):
    return re.sub(r'[^A-Z0-9]','',s.upper())

def sky(ra,dec):
    a,b=np.radians([ra,dec])
    return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]).T

def matched():
    from scipy.spatial import cKDTree
    ps=E/'planets.csv'
    if not ps.exists():
        from archive import get,TAP
        ps.write_bytes(get(TAP+'select+hostname,hd_name,ra,dec,pl_orbper+from+pscomppars&format=csv'))
    hosts=set()
    coord=[]
    for r in csv.DictReader(ps.open()):
        coord.append((num(r['ra']),num(r['dec'])))
        hosts.update([compact(r['hd_name']),compact(r['hostname'])])
    ccat=cKDTree(sky(*np.array(coord).T))
    cor=defaultdict(list)
    for r in csv.DictReader(coralie().open()):
        if num(r['snr'])>=18:cor[r['target_name']].append(r)
    hcat=defaultdict(list)
    for r in csv.DictReader(harps().open()):
        if r['main_id_simbad'] and num(r['drs_snr'])>=15 and r['ins_mode']=='HAM':
            hcat[r['main_id_simbad']].append(r)
    names=[n for n,g in hcat.items() if np.isfinite(num(g[0]['ra_simbad'])+num(g[0]['dec_simbad']))]
    ht=cKDTree(sky(*np.array([(num(hcat[n][0]['ra_simbad']),num(hcat[n][0]['dec_simbad'])) for n in names]).T))
    rank=[]
    for n,rs in cor.items():
        if len(rs)<30 or len(rs)>190:continue
        pos=sky(*np.median([(num(r['s_ra']),num(r['s_dec'])) for r in rs],axis=0))
        if not np.isfinite(pos).all():continue
        if compact(n) in hosts or ccat.query(pos)[0]*206265<45:continue
        sep,idx=ht.query(pos); hn=names[idx] if sep*206265<25 else ''
        h=hcat[hn]
        nh=len({int(num(r['drs_bjd'],0)) for r in h})
        ts=np.array([num(r['t_min']) for r in rs])
        nc=len(set(ts.astype(int)))
        if nc<30:continue
        after=(ts>56965).sum()
        snr=np.median([num(r['snr']) for r in rs])
        # Emphasize independent follow-up power, late data, and distinct nights.
        priority=1.5*np.log1p(min(nh,60)) + np.log1p(min(after,30)) + .012*min(90,snr) + .02*min(80,nc) - .015*len(rs)
        rank.append((round(float(priority),3),n,hn,len(rs),nc,nh,int(after),round(float(snr),1),round(float(sep*206265),1)))
    return sorted(rank,reverse=True)

def read_header(dp):
    if not re.fullmatch(r'ADP\.[0-9T:.\-]+',dp):raise ValueError(dp)
    url='https://archive.eso.org/hdr?DpId='+dp
    raw=subprocess.check_output(['curl','--compressed','-fsS','--max-time','35',url])
    h=dict(re.findall(r'^HIERARCH ESO QC (.+?)\s*=\s*([^/\n]*)',html.unescape(raw.decode('utf8','replace')),re.M))
    if 'BJD' not in h or 'CCF RV' not in h:raise ValueError(dp+' missing velocity')
    keys=['BJD','CCF RV','CCF RV ERROR','CCF BIS SPAN','CCF FWHM','CCF CONTRAST','BERV','SCIRED CHECK','CCF MASK','SCIRED DRIFT CHECK']
    return {k:h.get(k,'').strip().strip("'").strip() for k in keys}

def headers(names):
    todo=defaultdict(list)
    for r in csv.DictReader(coralie().open()):
        if r['target_name'] in names and num(r['snr'])>=18:todo[r['target_name']].append(r)
    p=E/'headers.jsonl'
    done={json.loads(x)['dp_id'] for x in p.read_text().splitlines()} if p.exists() else set()
    err=0
    for n in names:
        print(n,len(todo[n]),time.strftime('%H:%M:%S'),flush=True)
        for r in sorted(todo[n],key=lambda e:e['t_min']):
            if r['dp_id'] in done:continue
            start=time.monotonic()
            try:
                record={**r,**read_header(r['dp_id'])}
                with p.open('a') as f:f.write(json.dumps(record)+'\n')
                done.add(r['dp_id'])
                err=0
            except Exception as exc:
                print('skipped',r['dp_id'],str(exc)[:100],flush=True)
                err+=1
                if err>=4:raise
                time.sleep(6*err)
            time.sleep(max(.3,1.45-(time.monotonic()-start)))

if __name__=='__main__' and sys.argv[1]=='rank':
    with (E/'rank.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow('priority,name,HARPS,exposures,nights,nHARPS,late,SNR,sep_arcsec'.split(','))
        w.writerows(matched())
if __name__=='__main__' and sys.argv[1]=='fetch':
    headers(sys.argv[2:])

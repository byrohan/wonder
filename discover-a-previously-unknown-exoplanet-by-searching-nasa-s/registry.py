"""Compact, deterministic discovery and rejection ledger, excluding raw mission files."""
from ranking import *
A=Path('evidence')
A.mkdir(exist_ok=True)

def write_csv(name,data):
    with (A/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)

def blocked():
    r=candidates()
    selected=shortlist(r)
    scores={(int(x['kic']),int(x['index'])):float(x['signed_rank_tail']) for x in csv.DictReader((D/'reserved.csv').open())}
    high={(k,i) for k,i,x in selected}
    bystar=defaultdict(list)
    for k,i,x in r:bystar[k].append((i,x))
    sample=[]
    for k in selection():
        entries=bystar.get(k,[])
        digest=str(np.load(D/f'{k}.npz')['sha256'])
        record=dict(kic=k,sha256_prefix=digest[:16],npeaks=len(entries))
        for sign,group in [(1,'dip'),(-1,'rise')]:
            subset=[(i,x) for i,x in entries if x['sign']==sign]
            record[group+'_screen_count']=sum((k,i) in high for i,x in subset)
            record[group+'_top_period']=subset[0][1]['period'] if subset else ''
            record[group+'_peak_score']=subset[0][1]['grid'] if subset else ''
            record[group+'_min_rank_p']=min([scores.get((k,i),1.) for i,x in subset],default='')
        sample.append(record)
    write_csv('multis.csv',sample)
    kept=[]
    for k,i,x in r:
        if (k,i) not in high and scores.get((k,i),1)>.001:continue
        kept.append(dict(kic=k,index=i,sign=x['sign'],period_d=x['period'],epoch_BKJD=x['epoch'],
                  width_h=round(24*x['duration'],5),discovery_grid=x['grid'],train=x['train'][2],reserved=x['test'][2],
                  full=x['full'][2],rank_p=scores.get((k,i),''),screen=int((k,i) in high),
                  tce_match=int(bool(tces(k,x['period'])))))
    write_csv('screen.csv',kept)
    print('stars, scored, peaks, screened, reserved score tests',len(sample),len(bystar),len(r),Counter(x['sign'] for k,i,x in selected),len(scores))
    for key in ['dip','rise']:
        print(key,sum(x[key+'_screen_count']>0 for x in sample),'hosts')
    multi=[(k,i,s) for (k,i),s in scores.items() if sum(x['koi_disposition']=='CONFIRMED' for x in groups()[k]['koi'])>=3]
    print('post hoc high-multiplicity subset',len(multi),sorted(multi,key=lambda x:x[2])[:3])

if __name__=='__main__':blocked()

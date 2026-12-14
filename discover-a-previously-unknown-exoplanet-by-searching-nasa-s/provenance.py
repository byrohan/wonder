"""Crossmatch discovery ephemerides against earlier pipeline releases and the entire DR25 sample."""
from physical import *
from urllib.parse import urlencode

def tap(query,stem):
    path=D/(stem+'.csv')
    if not path.exists():
        args={'query':query,'format':'csv'}
        path.write_bytes(get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(args)))
    return list(csv.DictReader(path.open()))

def releases(ids):
    for table in ['q1_q12_tce','q1_q16_tce','q1_q17_dr24_tce','q1_q17_dr25_tce']:
        query=f"select kepid,tce_period,tce_time0bk,tce_duration from {table} where kepid in ({','.join(map(str,ids))})"
        result=tap(query,table+'-'+'-'.join(map(str,ids)))
        print(table)
        for k in ids:print(k,sorted([num(x['tce_period']) for x in result if int(x['kepid'])==k]))

def contamination(k,r):
    # Drift by at most 0.75 durations over the full mission, epoch match within one duration.
    p,e,d=[r[x] for x in ('period','epoch','duration')]
    matches=[]
    for x in rows('tces'):
        if int(x['kepid'])==k:continue
        po=num(x['tce_period']);eo=num(x['tce_time0bk'])
        if not po>0:continue
        for ratio in [.25,1/3,.5,1.,2.,3.,4.]:
            if abs(p/po-ratio)*1460/ratio>d*.75:continue
            epoch=eo+round((e-eo)/po)*po
            if abs(phase(epoch,min(p,po),e))<d:matches.append((x['kepid'],po,eo,ratio))
    return matches
if __name__=='__main__':
    releases(sorted(SEEDS))
    for k,(i,tic) in SEEDS.items():
        folder="spectral" if k==10657406 else "blind"
        if not (D/folder/f"{k}.json").exists():continue
        r=lead(k)
        print('DR25 cross-star matches',k,contamination(k,r))
        print('KOI periods',sorted(num(x['koi_period']) for x in groups()[k]['koi']))
        print('KeplerARCH periods',sorted(num(x['Period']) for x in groups()[k]['arch']))

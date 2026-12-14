"""Rebuild small summary products from cached scans and prediction tables."""
import csv,json,sys
from pathlib import Path
from collections import Counter
from ranking import candidates,D

def save(name,rows):
    if not rows:raise ValueError('No data for '+name)
    with (Path('evidence')/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def controls():
    rows=[]
    for k,n in [(9718066,348),(8280511,256),(10130039,198)]:
        score=json.loads((D/'spectral'/f'{k}.json').read_text())[0]['grid']
        for i in range(n):
            item=json.loads((D/f'null{k}'/f'{i}.json').read_text())
            rows.append(dict(kic=k,observed=score,**item,exceeds=int(item['peak']>=score)))
        sub=[r for r in rows if r['kic']==k]
        print(k,score,len(sub),max(r['peak'] for r in sub),sum(r['exceeds'] for r in sub))
    save('controls',rows)

def census(folder):
    rows=candidates(folder)
    out=[]
    for k,i,r in rows:
        if r['grid']<7.25 or r['local'][2]<6:continue
        out.append(dict(kic=k,index=i,sign=r['sign'],period_d=r['period'],epoch_bkjd=r['epoch'],
                        hours=24*r['duration'],grid=r['grid'],local_score=r['local'][2]))
    ids=sorted({k for k,i,r in rows})
    print(folder,len(ids),len(rows),Counter(r['sign'] for r in out))
    save(folder+'-hits',out)
    Path('evidence',folder+'-ids.txt').write_text('\n'.join(map(str,ids))+'\n')

def rv():
    for name in ['prediction','dace_test','harps_scan']:
        with (D/'eso'/(name+'.csv')).open() as f:
            rows=list(csv.DictReader(f))
        if name=='harps_scan':rows=[x for x in rows if x['rank']=='1']
        print(name,len(rows))
        save(name,rows)
if __name__=='__main__':
    Path('evidence').mkdir(exist_ok=True)
    for task in sys.argv[1:]:
        if task=='controls':controls()
        elif task=='rv':rv()
        elif task in ('spectral','singles'):census(task)
        else:raise ValueError(task)

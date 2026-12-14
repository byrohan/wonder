"""Tabulate held-out predictions. Do not adjust periods based on these results."""
from transit import *
from collections import Counter

def candidates(folder='blind'):
    rows=[]
    for f in sorted((D/folder).glob('*.json')):
        k=int(f.stem)
        for idx,r in enumerate(json.loads(f.read_text())):
            rows.append((k,idx,r))
    return rows

def tces(k,p):
    g=groups()[k]['tces']
    return [num(x['tce_period']) for x in g if abs(num(x['tce_period'])/p-1)<.001]

def show(rows,count=20):
    print('KIC index sign period duration_h grid train test full depth_ppm positive/total strongest_fraction TCE')
    for k,idx,r in sorted(rows,key=lambda a:-a[2]['full'][2])[:count]:
        p=r['period']
        a=r['full']
        print(k,idx,r['sign'],round(p,6),round(24*r['duration'],2),r['grid'],r['train'][2],r['test'][2],a[2],round(a[0],2),f'{a[4]}/{a[3]}',a[5],str(tces(k,p)) if tces(k,p) else '')

def shortlist(rows):
    return [(k,i,r) for k,i,r in rows if r['test'][2]>=3 and r['train'][2]>=5 and r['full'][2]>=7 and r['full'][5]<.35 and r['test'][3]>=3]

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--folder',default='blind')
    ap.add_argument('--limit',type=int,default=15)
    a=ap.parse_args()
    rows=candidates(a.folder)
    short=shortlist(rows)
    print('searched',len({k for k,i,r in rows}),'peaks',len(rows),'screened in',Counter(r['sign'] for k,i,r in short))
    show(short,a.limit)

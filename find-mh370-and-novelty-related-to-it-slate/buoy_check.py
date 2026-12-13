"""Standard library. Recompute drift validation on matched device/date pairs."""
import csv
from collections import defaultdict
import gzip
from swath_check import R,rows

NAMES=['march8','lag15','lag3']
MODELS=['rest','glob','g12']


def main():
    obs=list(rows('observed_inside'))
    pos=[r for r in obs if int(r['in_raw'])]
    print('Inside at any available fix:',len(pos),'fixes',len(set(r['ID'] for r in pos)),'buoys')
    assert sum(r['hour']=='6' for r in pos)==10
    z=defaultdict(dict)
    with gzip.open(R/'buoy_forecasts.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            if r['common']!='True' or r['state'] not in ('on','off'):continue
            if r['model']!='rest' and (float(r['wind']) or ((int(r['depth'])==15)!=(r['state']=='on'))):continue
            k=r['ID'],r['day']
            z[k][r['start'],r['model']]=r
    keep=[v for v in z.values() if len(v)==9]
    print(len(keep),'matched IDs × dates, from',len({v['march8','glob']['ID'] for v in keep}),'IDs')
    for rule in ('raw','first'):
        for name in NAMES:
            entry=[]
            for model in MODELS:
                a=[v[name,model] for v in keep]
                b=[(int(r['in_'+rule]),int(r['guess_'+rule])) for r in a]
                entry.append((sum(q for q,p in b),sum(q*p for q,p in b),sum((1-q)*p for q,p in b)))
            print(rule,name,'(positive, hit, false alarm) for rest, GlobCurrent, GLORYS12',entry)
    x=[r for r in rows('buoy_local') if r['day']=='24']
    assert len(x)==32 and max(float(r['inward_km']) for r in x)<-12
    for m in ['glob','g12']:
        q=[r for r in x if r['model']==m]
        print(m,'closest to polygon',-max(float(r['inward_km']) for r in q),'km')
        print('06 UTC central',[(r['error_km'],r['inward_km']) for r in q if r['hour']=='6' and r['field_day']=='0.5000000' and r['hours']=='1'])
    a=[float(r['margin_km']) for r in obs if r['day']=='24' and r['ID']=='300234011279030']
    assert len(a)==4 and min(a)>51


if __name__=='__main__':main()

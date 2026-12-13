"""Audit per-trajectory counts and where the extremal comparisons come from."""
import csv
from collections import defaultdict
import gzip
from swath_check import R,rows


def main():
    t={int(r['source']):r for r in rows('replay_sites')}
    results=defaultdict(list)
    changes=[]
    hits=0
    fields=['model','depth','rms_km','law','source','n']
    with gzip.open(R/'season_counts.csv.gz','rt') as f,gzip.open(R/'season_daily.csv.gz','rt') as g:
        for r,d in zip(csv.DictReader(f),csv.DictReader(g),strict=True):
            assert all(r[k]==d[k] for k in fields)
            n=int(r['n'])
            assert n==2048 and int(r['missing'])==0
            assert len(d)==len(fields)+39
            total=sum(int(d[s]) for s in d if s not in fields)
            five=sum(int(d[f'd{j}']) for j in range(21,26))
            assert total==int(r['total'])==int(r['early'])+int(r['later'])+int(r['five'])
            assert five==int(r['five'])
            a,b,c,e,u=map(int,(r['distinct'],r['multi'],r['first_distinct'],r['ever_five'],r['later_only']))
            assert 0<=c<=a<=n and b<=a and u+e<=a and b+a<=total
            changes.append(a-c)
            results[int(r['source'])].append((a,c,e,u,b,total))
            hits+=n
    assert len(t)==len(results)==1688 and all(len(v)==24 for v in results.values())
    print(hits,'paths. Maximum difference in paths ever inside from exact repeats',max(changes))
    hi={k:max(q[0] for q in v) for k,v in results.items()}
    lo={k:min(q[1] for q in v) for k,v in results.items()}
    peak=max(lo,key=lo.get)
    trough=min(hi,key=hi.get)
    print('Largest minimum',peak,lo[peak],t[peak])
    print('Smallest maximum',trough,hi[trough],t[trough])
    assert (peak,lo[peak],trough,hi[trough])==(1058,2043,1664,1226)
    print('At least 80% in every run',sum(a>=.8*n for a in lo.values()))
    print('All vs none across settings',sum(min(z[0] for z in v)==0 and max(z[0] for z in v)==n for v in results.values()))
    for dx in [0,10,20,30]:
        by_lat=defaultdict(list)
        for k,v in t.items():
            if k and abs(float(v['offset_nm']))<=dx:by_lat[float(v['south'])].append(lo[k])
        passed=[s for s,q in by_lat.items() if min(q)>=.8*n]
        spans=[]
        for s in sorted(passed):
            if spans and abs(s-spans[-1][1]-.025)<1e-6:spans[-1][1]=s
            else:spans.append([s,s])
        print('80% across all cases and offsets within',dx,'NM',spans)
        if dx==20:assert spans==[[31.175,31.45]]
    a=list(rows('season_verify'))
    assert len(a)==240 and sum(int(r['bit_changes']) for r in a)==0
    print('Direct individual-feature replay',sum(int(r['n']) for r in a),'paths, zero changes')


if __name__=='__main__':main()

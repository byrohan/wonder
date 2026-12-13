"""Check numerical sensitivity and direct GIS counts offline."""
import gzip,csv
from swath_check import R,rows
from collections import defaultdict


def main():
    ss=list(rows('replay_stress'))
    assert len(ss)==56
    trials=defaultdict(dict)
    for row in ss:
        key=row['model'],int(row['depth']),float(row['rms_km'])
        n=int(row['n'])
        assert n==8192
        lo,hi=[sum(int(row[f'sar_{k}_d{j}']) for j in range(5))/n for k in ('low','high')]
        diff=lo-hi
        assert abs(diff-float(row['sar_diff']))<6e-8
        assert float(row['sar_min'])-1e-7<=diff<=float(row['sar_max'])+1e-7
        trials[key][row['variation']]=diff
        if row['variation']=='fine':
            print(key,round(lo,3),round(hi,3),round(diff,3))
    assert len(trials)==8
    delta=max(abs(q['fine']-q['same']) for q in trials.values())
    adverse=[k for k,q in trials.items() if q['fine']<0]
    assert adverse==[('g12',0,2.2224)]
    print('Maximum change in difference after time-step refinement',delta)
    print('Case reversing the order',adverse[0],trials[adverse[0]])
    assert all(q[k]>0 for q in trials.values() for k in ('midnight','left10','right10'))
    v=list(rows('replay_validate'))
    print('Interpolation check',sum(int(x['flips']) for x in v),'flips among',sum(int(x['n']) for x in v))
    s={int(r['source']) for r in rows('replay_sites')}
    assert len(s)==1688
    counts=defaultdict(int)
    with gzip.open(R/'replay_counts.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            counts[int(row['source'])]+=1
            n=int(row['n'])
            days=sum(int(row[f'd{j}']) for j in range(5))
            assert 0<=int(row['multiple'])<=int(row['distinct'])<=n
            assert int(row['low'])<=min(days,int(row['h00']),int(row['h12']))
            assert max(days,int(row['h00']),int(row['h12']))<=int(row['high'])<=n*5
    assert set(counts)==s and set(counts.values())=={24}


if __name__=='__main__':main()

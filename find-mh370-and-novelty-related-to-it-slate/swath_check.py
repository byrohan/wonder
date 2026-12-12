"""Offline, standard-library audit of the chart fits and overflight counts."""
import csv
from collections import defaultdict
from pathlib import Path
R=Path(__file__).parent/'results'


def rows(n):
    with (R/(n+'.csv')).open() as f:yield from csv.DictReader(f)


def case(x):
    return int(x['model']),float(x['wind'])


def main():
    a=[float(r['visible_iou']) for r in rows('swath_test') if r['fit'].startswith('br')]
    assert len(a)==10 and min(a)>.94
    t=list(rows('swath_photos'))
    assert len(t)==57*4*12 and len({r['photo'] for r in t})==57
    print('Worst cross-panel IoU',min(a),'57 photo positions, smallest margin',min(float(r['margin_px']) for r in t))
    assert min(float(r['margin_px']) for r in t)>0
    origin=list(rows('launch_rings'))
    assert [int(x['ring']) for x in origin]==[2]*99+[3]*100
    assert all(abs(float(x['radius_km'])-int(x['ring'])*1.852)<.02 for x in origin)
    b=defaultdict(list)
    for r in rows('bran_margin'):
        b[case(r)].append((int(r['ring']),[float(r[f'd{j}'])>=0 for j in range(5)]))
    assert len(b)==4 and {len(q) for q in b.values()}=={199}
    for r in rows('bran_counts'):
        if r['hour']!='6':continue
        v=[a for ring,a in b[case(r)] if int(r['ring']) in (0,ring)]
        daily=list(map(sum,zip(*v)))
        assert daily==[int(r[f'd{j}']) for j in range(5)]
        visits=list(map(sum,v))
        assert [visits.count(j) for j in range(6)]==[int(r[f'times{j}']) for j in range(6)]
        assert sum(x>0 for x in visits)==int(r['distinct'])
        assert sum(x>=2 for x in visits)==int(r['multiple'])
        assert sum(daily)==int(r['total']) and len(v)==int(r['n'])
        if int(r['ring'])==0:
            print(case(r),daily,'distinct',r['distinct'],'mean days',round(sum(daily)/len(v),4))
    a=list(rows('bran_sensitivity'))
    assert len(a)==4*4*12*5
    for r in a:
        z=[int(r[n]) for n in ('item_min','day_min','central','day_max','item_max')]
        assert z==sorted(z)
    low=[r for r in a if case(r)[1]==1.2]
    high=[r for r in a if case(r)[1]==3.]
    assert len(low)==len(high)
    lo=min(int(r['item_min']) for r in low)
    hi=max(int(r['item_max']) for r in high)
    assert min(int(r['robust_unique']) for r in low)==199
    assert lo>hi
    print('Across the scenarios: low windage at least',lo,'object-days, high windage at most',hi)


if __name__=='__main__':main()

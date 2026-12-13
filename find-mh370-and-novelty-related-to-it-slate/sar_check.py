"""Offline audit for comparison of search charts with the public vector areas."""
from swath_check import rows,case
import statistics


def main():
    daily=list(rows('sar_daily'))
    repeats=list(rows('sar_repeats'))
    assert sum(int(r['rows']) for r in daily)==387
    assert sum(int(r['new_rows']) for r in daily)==369
    assert len(repeats)==18
    assert set(int(r['repeated_label']) for r in repeats)=={31,35}
    for r in daily:
        d=float(r['raw_km2'])-float(r['first_only_km2'])
        assert abs(d-float(r['extra_km2']))<.001
        if d>0:print(r['date'],'additional union area with repeated polygons',round(d,1),'km²')
    for j in range(5):
        t=[r for r in rows('sar_chart') if int(r['panel'])==j]
        assert len(t)==39
        for r in t:
            v=int(r['overlap'])/(int(r['chart'])+int(r['layer'])-int(r['overlap']))
            assert abs(float(r['iou'])-v)<6e-8
        z=sorted(t,key=lambda r:-float(r['iou']))
        assert int(z[0]['day'])==21+j and float(z[0]['iou'])>.95 and float(z[1]['iou'])<.38
    hits=[r for r in rows('sar_photos') if int(r['lag'])==0]
    assert len(hits)==132 and sum(int(r['inside']) for r in hits)==130
    new={(case(r),r['path']):r for r in rows('sar_margin')}
    old={(case(r),r['path']):r for r in rows('bran_margin')}
    assert new.keys()==old.keys() and len(new)==796
    tests=list(rows('sar_bran'))
    for r in tests:
        if int(r['hour'])!=6 or float(r['erode_km']):continue
        a=[q for (key,i),q in new.items() if key==case(r)]
        per=[sum(float(q[f'd{j}'])>=0 for j in range(5)) for q in a]
        for j in range(5):assert sum(float(q[f'd{j}'])>=0 for q in a)==int(r[f'd{j}'])
        assert sum(per)==int(r['total']) and sum(k>0 for k in per)==int(r['distinct'])
        print(case(r),sum(per),'object-days',r['distinct'],'distinct paths inside')
    added=[float(q['d1']) for k,q in new.items() if k[0]==(16,1.2) and float(q['d1'])>=0>float(old[k]['d1'])]
    assert len(added)==34
    print('BRAN2016 March 29, added paths',len(added),'median margin',round(statistics.median(added),3),'km')
    lower=min(int(r['item_min']) for r in tests if case(r)[1]==1.2)
    upper=max(int(r['item_max']) for r in tests if case(r)[1]==3)
    assert (lower,upper)==(345,312)
    print('Timing and edge extremes',lower,upper)


if __name__=='__main__':main()

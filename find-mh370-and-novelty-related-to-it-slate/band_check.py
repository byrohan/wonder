"""Offline recomputation from the measured chart coordinates and the published trial table."""
import csv
from pathlib import Path

def csv_rows(s):
    with (Path('results')/(s+'.csv')).open() as f:
        return list(csv.DictReader(f))

def run():
    rows=csv_rows('anchors')
    assert len(rows)==648 and all(r['in_southern_third']=='True' for r in rows)
    print('Maximum absolute inferred offset in km',max(abs(float(a['axis_offset_km'])) for a in rows))
    test=csv_rows('restricted')
    for d in (0,15):
        g=[a for a in test if int(a['depth'])==d]
        print(d,'m',len(g),'cases')
        z={int(r['translation_km']):float(r['best_km']) for r in csv_rows('translations') if int(r['depth'])==d}
        for r in g:
            # On this data the allowed translations form a single interval.
            allowed={s:v for s,v in z.items() if s>=int(r['min_shift']) and s<=int(r['max_shift'])}
            assert len(allowed)-1==int(r['controls'])
            assert sum(v<z[0] for v in allowed.values())==int(r['improve'])
            assert min(allowed,key=allowed.get)==int(r['best_shift'])
        print('controls',sorted(set(int(r['controls']) for r in g)),'better',set(int(r['improve']) for r in g))
    a=csv_rows('cartography')
    for i in range(0,len(a),2):
        s=sorted(a[i:i+2],key=lambda x:x['cosine'],reverse=True)
        assert s[0]['predicted']==s[0]['model']
    print('Correct source preferred on all four plotted path sets, pooled and omit-one fits.')

if __name__=='__main__':run()

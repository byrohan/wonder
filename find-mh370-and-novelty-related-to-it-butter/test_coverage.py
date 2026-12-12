"""Offline controls for the local GIS comparison."""
from compare_coverage import compare
from pathlib import Path
import json,tempfile
ref=Path('results/MH370-records.geojson')
a=json.loads(ref.read_text())
assert all(r['outside_km2']==0 and r['intersection_pct']==100 for r in compare(ref,[ref,ref]))
with tempfile.TemporaryDirectory(dir='.') as d:
    p=Path(d)/'one.geojson'
    q=Path(d)/'rest.geojson'
    p.write_text(json.dumps(dict(type='FeatureCollection',features=a['features'][:1])))
    rows=compare(ref,[p],q)
    assert [r['intersection_pct'] for r in rows]==[100,0,0]
    assert {k['properties']['code'] for k in json.loads(q.read_text())['features']}=={'N','E'}
    try:compare(ref,[p],q)
    except FileExistsError:pass
    else:raise AssertionError('overwrote a file')
print('Known matches, duplicate polygons, non-matches and output protection passed')

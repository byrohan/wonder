"""Verify linked metadata, geodesic areas, analytic containment, and scenario counts."""
from .worldview import *
from pathlib import Path
from shapely.geometry import shape
def check():
    d=pd.read_csv(R/'worldview_parts.csv')
    assert len(d)==d.granule.nunique()==40 and d.strip.nunique()==2
    v=d.pivot(index=['strip','part'],columns='mode',values='utc')
    assert len(v)==20 and (pd.to_datetime(v.ms)-pd.to_datetime(v.pan)).abs().max()<=pd.Timedelta(milliseconds=1)
    k=pd.read_csv(R/'wv_details.csv')
    assert len(k)==20
    for a in k.itertuples():
        spec=json.loads((NET/f'record_{a.granule}.umm').read_bytes())
        assert spec['GranuleUR']==d[d.granule==a.granule].name.iloc[0]
        assert spec['AccessConstraints']['Value']==1
    g=json.loads((R/'worldview.geojson').read_bytes())['features']
    p={v['properties']['granule']:shape(v['geometry'])for v in g}
    assert set(d.granule)==set(p) and all(x.is_valid for x in p.values())
    raw=[sh.union_all([p[x]for x in d[(d['mode']=='pan')&d.utc.str.startswith(t)].granule])for t in DATES]
    inter=raw[0].intersection(raw[1])
    a=abs(GEOD.geometry_area_perimeter(sh.orient_polygons(inter))[0])*1.e-6
    print('separate lonlat union',a)
    assert abs(a-2136.24)<1
    for filename in ['image_windows','wv_windows']:
        for ft in json.loads((R/(filename+'.geojson')).read_bytes())['features']:
            ids=ft['properties']['granules'].split()
            assert set(ids)<=set(p)
            geom=shape(ft['geometry'])
            assert geom.is_valid and not geom.is_empty
            lost=metrics(geom).difference(sh.union_all([metrics(p[id])for id in ids]))
            print(filename,ids,'km² outside footprint',lost.area/1e6)
            assert lost.area/geom.area<.01
    t=pd.read_csv(R/'wv_more.csv')
    assert len(t)==180 and (t.interior>0).sum()==5 and (t.here25>0).sum()==19
    t=pd.read_csv(R/'wv_intersection.csv')
    u=t[(t.pitch_m==125)&(t['mode']!='union')]
    assert len(u)==9 and u.within25NM.sum()==286 and u.within10NM.sum()==0
    t=pd.read_csv(R/'wv_validation.csv')
    for name,ref in [('glob',18.65),('g12',32.89)]:
        d=t[(t.model==name)&(t.state=='on')&(t.period=='2014')&(t.d0>20)&(t['mode']=='15m')]
        assert len(d)==1 and int(d.n.iloc[0])==15 and abs(d.med.iloc[0]-ref)<.01
if __name__=='__main__':check()

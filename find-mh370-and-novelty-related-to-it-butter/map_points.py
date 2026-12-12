"""Independent point-in-ring audit with no polygon repair or projection."""
from contacts import public
from grid import shapes,SITES,np,RESULTS,contains_xy
import json,shapely
from evidence import export
from compare_public import SOURCES
def check():
    rows=[]
    for key,h in {**SOURCES,'atsb-2014-2017-deeptow-sss':'13f707eaa49a847584a9396f6fb8f59ebadf466f02d1a37a74ba6223e5b06e30'}.items():
        p=public(key+'.json','https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/'+key+'.geojson',h)
        for k,xy in SITES.items():
            edges=shapes('records')[k]
            x,y=[(np.arange(-1250,1251)+np.floor(z*25000)+.5)/25000 for z in xy]
            j,i=np.where(contains_xy(edges,x[None,:],y[:,None]))
            u,v=x[i],y[j]
            anymatch=np.zeros(len(v),bool)
            for feature in json.loads(p.read_text())['features']:
                g=feature['geometry']
                for poly in g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]:
                    ok=None
                    for ring in poly:
                        a,b=np.asarray(ring).T[:2]
                        if a.max()<u.min() or a.min()>u.max() or b.max()<v.min() or b.min()>v.max():
                            if ok is None:break
                            continue
                        part=shapely.Polygon(ring)
                        shapely.prepare(part)
                        mask=contains_xy(part,u,v)
                        if ok is None:ok=mask
                        else:ok&=~mask
                    if ok is not None:anymatch|=ok
            rows.append(dict(source=key,id={6:'N',7:'S'}[k],count=len(v),inside=anymatch.sum(),pct=round(anymatch.mean()*100,4)))
            print(rows[-1],flush=True)
    export('map_points',rows)
if __name__=='__main__':check()

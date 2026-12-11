"""Join unlisted shortlists to Arosio et al.'s Irish Shelf Seabed Geomorphological Map."""
import argparse
import hashlib
from pathlib import Path
import shutil
from zipfile import ZipFile

import geopandas as gp
import numpy as np
import pandas as pd
import shapely as sh

from fetch import CACHE,get,catalog
from inventories import gsi,nms,ukho,xy
from steam import legs,blind
import coastwise,shelf

SOURCE='https://data.marine.ie/data/5101177f-7ab0-4814-ba21-a00bf3027b8a.zip'
HASH='4ce3999d5edbab11d483752e18c34416689a276cd454da08358726fdc92a9aa2'


def source():
    outer=get('landforms.zip',SOURCE)
    with outer.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=HASH:
            raise ValueError('ISSGM 2023 changed. Inspect archive and schema.')
    inner=CACHE/'issgm23.zip'
    with ZipFile(outer) as z:
        names=[q for q in z.namelist() if q.endswith('/ISSGM23_shapefiles.zip')]
        assert len(names)==1
        if not inner.exists() or inner.stat().st_size!=z.getinfo(names[0]).file_size:
            with z.open(names[0]) as src,inner.open('wb') as out:
                shutil.copyfileobj(src,out,1<<20)
    return inner


def annotate(df):
    inner=source()
    tree=sh.STRtree(sh.points(xy(df)))
    sources=['Glacial_landforms','Marine_landforms','Various_fields','Solid_Earth','Substrates']
    f=df.copy()
    for layer in sources:
        path='/vsizip/'+str(inner.resolve())+'/ISSGM23_shapefiles/ISSGM23_'+layer+'.shp'
        name='Substrate' if layer=='Substrates' else 'Morphology'
        a=gp.read_file(path,columns=[name])
        assert a.crs.to_epsg()==32629
        j,i=tree.query(a.geometry.values,predicate='intersects')
        f[layer]=None
        f.loc[i,layer]=a[name].values[j]
        if layer=='Substrates':
            for col,prefix in [('soft','Thicker'),('bedrock','Sub-cropping'),('till','Surfacing')]:
                f[col]=False
                f.loc[i[a[name].str.startswith(prefix,na=False).values[j]],col]=True
    f['field']=f.Various_fields.eq('FIELD OF RIDGES')
    f['solid']=f.Solid_Earth.notna()
    f['landform']=f.Glacial_landforms.notna()|f.Marine_landforms.notna()
    f['context']=f.field|f.solid|f.landform|f.bedrock
    return f


def select(keys,dbs):
    f=blind(keys,dbs)
    take=((f['rank']<=40)&(f.length>=20)&(f.hi>=1.4)&(f.depth>=7)&
          (f.aspect>=1.5)&(f.cover>=.9))
    a=f[take].copy()
    a['priority']=a.score/np.sqrt(1+np.log(a.n200*a.n500))
    return a.sort_values('priority',ascending=False,kind='stable')


def run(stage):
    dbs=gsi(),nms(),ukho()
    groups={'initial':legs('initial'),'coastal':coastwise.selection(catalog())}
    if stage=='all':
        groups['shelf']=shelf.selection(catalog())
    samples=[select(keys,dbs).assign(group=key) for key,keys in groups.items()]
    known=dbs[0][['x','y']].copy().assign(group='GSI')
    f=annotate(pd.concat(samples+[known],ignore_index=True))
    rows=[]
    for group,g in f.groupby('group',sort=False):
        for n in ([len(g)] if group=='GSI' else [len(g),min(10,len(g))]):
            d=g.iloc[:n]
            keys=['soft','till','bedrock','field','solid','landform','context']
            rows.append(dict(group=group,n=n,**{k:int(d[k].sum()) for k in keys}))
    print(pd.DataFrame(rows).to_string(index=False))
    return f


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['first133','all'])
    run(parser.parse_args().stage)

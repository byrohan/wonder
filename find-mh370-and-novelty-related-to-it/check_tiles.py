"""Test a current-COG storage hypothesis for the two R4 public-image blanks.

Point-support query of every tile intersecting each simplified blank outline,
rather than relying exclusively on the perimeter of their bounding boxes.
"""
import json
import numpy as np
import rasterio
import shapely as sh
from shapely.geometry import shape
from sources import DATA,OUT
from geo import write_csv

def audit(sensor,f):
    g=shape(f['geometry'])
    with rasterio.open(DATA/(sensor+'.tif')) as ds:
        assert ds.crs.to_epsg()==4326
        h,w=ds.block_shapes[0]
        west,south,east,north=g.bounds
        col1,row1=(~ds.transform)*(west,north)
        col2,row2=(~ds.transform)*(east,south)
        r,c=ds.index(f['properties']['lon'],f['properties']['lat'])
        v=np.array([col1,col2,row1,row2])
        diff=np.abs(v-np.rint(v/[w,w,h,h])*[w,w,h,h])
        print(sensor,(h,w), 'order W E N S', diff.round(3))
        for j in range(int(row1//h),int(row2//h)+1):
            for i in range(int(col1//w),int(col2//w)+1):
                win=ds.block_window(1,j,i)
                footprint=sh.box(*ds.window_bounds(win))
                sub=g.intersection(footprint)
                if sub.area==0:
                    continue
                z=ds.read(1,window=win)
                valid=z[z!=0]
                yield dict(rank=f['properties']['rank'],sensor=sensor,row=j,col=i,
                           center=(r//h==j and c//w==i),region_fraction=round(sub.area/g.area,7),
                           nonzero=len(valid),levels=len(np.unique(valid)),total=z.size,
                           W_px=round(diff[0],3),E_px=round(diff[1],3),
                           N_px=round(diff[2],3),S_px=round(diff[3],3))

if __name__=='__main__':
    shapes={f['properties']['rank']:f for f in json.loads((OUT/'sites.geojson').read_text())['features']}
    rows=[]
    for rank,sensor in [(6,'gophoenix'),(7,'deeptow')]:
        group=list(audit(sensor,shapes[rank]))
        assert abs(sum(item['region_fraction'] for item in group)-1)<1e-5
        rows.extend(group)
    write_csv('tiles.csv',rows)

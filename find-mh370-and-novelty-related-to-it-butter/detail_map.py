"""Conservative single-display screen and exact overlap of independently tiled layers."""
import json
from collections import defaultdict
import numpy as np, pandas as pd, shapely, rasterio as rio
from pyproj import Geod
from scipy.ndimage import label,find_objects
from visibility import D,R,ROOT
from sea import FILES
from quality_control import project,dist_r6
G=Geod(ellps='WGS84')
keys=['gp','tow','dhj','auv']
def load(k,off):
    a=np.load(D/f'{k}_20_{off}.npy',mmap_mode='r')
    with rio.open(ROOT/f'{k}.tif') as ds:
        tr=ds.transform
        nr,nc=(ds.height-off)//20,(ds.width-off)//20
    f=a[:,2]==400
    flat=f&(a[:,3]==1)
    low=f&(a[:,7]-a[:,6]<=10)&(a[:,10]<=3)
    y,x,n,d,m,mode,l,h,avg,sd,diff,eq=a[low].T
    lon,lat=tr*(x.astype(float)*20+off+10,y.astype(float)*20+off+10)
    area=np.abs(tr.a*tr.e)*400*np.cos(np.radians(lat))*((np.pi/180)*6378137)**2*(1-.00669437999014)/(1-.00669437999014*np.sin(np.radians(lat))**2)**2
    df=pd.DataFrame(dict(layer=k,row=y.astype(int),col=x.astype(int),lon=lon,lat=lat,unique=d,mode_count=m,mode=mode,span=h-l,avg=avg,sd=sd,gradient=diff,area=area))
    tbl=np.zeros((nr,nc),np.uint8)
    tbl[a[:,0].astype(np.int32),a[:,1].astype(np.int32)]=1
    tbl[y.astype(int),x.astype(int)]=2
    summary=dict(layer=k,offset=off,full=int(f.sum()),flat=int(flat.sum()),low=int(low.sum()),flat_km2=area[d==1].sum()/1e6,low_km2=area.sum()/1e6)
    return df,(tr,tbl),summary
def overlay(src,charts,off):
    tr=charts[src.layer.iloc[0]][0]
    x=src.lon.values;y=src.lat.values
    dx=10*tr.a;dy=10*abs(tr.e)
    alt=np.zeros(len(src),float);other=np.zeros_like(alt)
    for k,(tr,tbl) in charts.items():
        if k==src.layer.iloc[0]:continue
        nx,ny=tr.a*20,-tr.e*20
        # Upper left of other grid relative to the source tile bounds.
        left=(x-dx-tr.c-tr.a*off)/nx
        top=(tr.f+tr.e*off-y-dy)/ny
        for i in range(3):
            for j in range(3):
                col=np.floor(left).astype(int)+i;row=np.floor(top).astype(int)+j
                sx=np.maximum(0,np.minimum(col+1,left+2*dx/nx)-np.maximum(col,left))*nx/(2*dx)
                sy=np.maximum(0,np.minimum(row+1,top+2*dy/ny)-np.maximum(row,top))*ny/(2*dy)
                v=tbl[np.clip(row,0,tbl.shape[0]-1),np.clip(col,0,tbl.shape[1]-1)]
                ok=(row>=0)&(row<tbl.shape[0])&(col>=0)&(col<tbl.shape[1])
                alt+=sx*sy*ok*(v==2)
                other+=sx*sy*ok*(v==1)
    src['also_low']=alt
    src['any_nonlow']=other
    src['single']=(alt+other<1e-8)
    return src
def grow(df,diag=False,minimum=1):
    if not len(df):return []
    yd=df.row.to_numpy();xd=df.col.to_numpy()
    y=yd-yd.min();x=xd-xd.min()
    mask=np.zeros((y.max()+1,x.max()+1),bool)
    mask[y,x]=True
    a,n=label(mask,np.ones((3,3)) if diag else None)
    idx=a[y,x]
    groups=np.argsort(idx)
    sizes=np.bincount(idx,minlength=n+1)
    end=np.cumsum(sizes)
    return [df.iloc[groups[end[i]-sizes[i]:end[i]]] for i in np.argsort(-sizes) if sizes[i]>=minimum and i>0]
def polygons(k,t,offset=0):
    with rio.open(ROOT/f'{k}.tif') as ds:
        tr=ds.transform
    # Construct with integer indices to avoid floating slivers or invalid shared edges
    c,r=t.col.values*20+offset,t.row.values*20+offset
    return shapely.affinity.affine_transform(shapely.coverage_union_all(shapely.box(c,r,c+20,r+20)),[tr.a,0,0,tr.e,tr.c,tr.f])
def process(off):
    frames={};charts={};rows=[]
    for k in keys:
        frames[k],charts[k],row=load(k,off);rows.append(row)
    for k,t in frames.items():
        t=overlay(t,charts,off)
        row=rows[keys.index(k)]
        row.update(single=int(t.single.sum()),flat_single=int((t.single&(t.unique==1)).sum()),double_50=int((t.also_low>=.5).sum()),other_50=int((t.any_nonlow>=.5).sum()),double_overlap_km2=(t.area*t.also_low).sum()/1e6)
        for tag,u in [('alone',t[t.single]),('strict',t[t.single&(t.span<=6)&(t.gradient<=2)]),('dual',t[t.also_low>=.5])]:
            groups=grow(u,False)
            print(off,k,tag,len(u),[(len(a),round(float(a.lon.mean()),4),round(float(a.lat.mean()),4),round(float(a.avg.mean()),1))for a in groups[:6]],flush=True)
    pd.concat(frames.values()).to_csv(D/f'blocks{off}.csv',index=False)
    pd.DataFrame(rows).to_csv(R/f'inventory{off}.csv',index=False,float_format='%.6f')
    print(pd.DataFrame(rows).round(3).to_string(index=False))
if __name__=='__main__':
    import sys
    process(int(sys.argv[1]) if len(sys.argv)>1 else 0)

"""Compare the Cork anomaly against other stretches of the same acquisition line.

The published grids combine all contributing measurements. They cannot isolate
a particular sonar pass. No locations are printed.
"""
import numpy as np
import pandas as pd
import shapely as sh
from scipy.ndimage import map_coordinates
from rasterio.windows import Window

from cork import KEY,tracks,tag,CACHE,gsi,nms,ukho
from grids import archive,members,open_member,change
from fetch import catalog,download
from echoes import horizontal


def geometry(seg,p):
    m=seg.project(p)
    centre=seg.interpolate(m)
    ss=np.arange(-50,51)*150.+m
    assert ss.min()>80 and ss.max()<seg.length-80
    a=sh.get_coordinates(sh.line_interpolate_point(seg,ss-80))
    b=sh.get_coordinates(sh.line_interpolate_point(seg,ss+80))
    d=(b-a)/np.linalg.norm(b-a,axis=1)[:,None]
    n=d[:,::-1]*[-1,1]
    signed=([p.x-centre.x,p.y-centre.y]@n[50])
    loc=sh.get_coordinates(sh.line_interpolate_point(seg,ss))
    along=np.arange(-60,61,2.5)
    across=np.arange(-55,56,2.5)
    X,Y=np.meshgrid(along,across)
    # Offsets relative to the feature's signed cross-track distance.
    z=(loc[:,None,None,:]+X[None,:,:,None]*d[:,None,None,:]+
       (Y[None,:,:,None]+signed)*n[:,None,None,:])
    print('cross-track separation in metres',round(abs(signed),3))
    return z,X,Y


def sample(r,coords,depth):
    x,y=change(32629,horizontal(r),coords[...,0],coords[...,1])
    j,i=(~r.transform)*(x,y)
    values=[]
    for row,col in zip(i,j):
        y0,x0=int(np.floor(row.min()))-2,int(np.floor(col.min()))-2
        w,h=int(np.ceil(col.max()))-x0+3,int(np.ceil(row.max()))-y0+3
        a=r.read(1,window=Window(x0,y0,w,h),boundless=True,fill_value=0,out_dtype='float32')
        a[(a==0)|(a==r.nodata)]=np.nan
        if depth:
            a[(a>-.2)|(a<-500)]=np.nan
        values.append(map_coordinates(a,[row-y0-.5,col-x0-.5],order=1 if depth else 0,
                                      cval=np.nan))
    return np.stack(values)


def measures(z,X,Y,width=15,wing=30):
    # A central strip and two flanks. Measure the typical high return in
    # each column relative to its flanks to avoid rewarding a shelf slope.
    left=np.nanmedian(z[:,Y[:,0]<-wing,:],axis=1)
    right=np.nanmedian(z[:,Y[:,0]>wing,:],axis=1)
    top=np.nanpercentile(z[:,abs(Y[:,0])<=width,:],90,axis=1)
    height=top-(left+right)/2
    return np.nanmedian(height,axis=1),np.nanpercentile(height,90,axis=1)


def main():
    dbs=gsi(),nms(),ukho()
    f=tag(pd.read_csv(CACHE/(KEY+'.csv')),dbs)
    t=f[f.dm>200].iloc[0]
    lines,segs=tracks()
    p=sh.Point(t.x,t.y)
    seg=min(segs,key=lambda a:a.distance(p))
    print('line length',round(seg.length,2))
    coords,X,Y=geometry(seg,p)
    legs=catalog()
    src=download(legs,'GRID_URL',KEY)
    with open_member(src,t.grid) as r:
        dep=sample(r,coords,True)
    src=download(legs,'BS_URL',KEY)
    assert len(members(src))==1
    with open_member(src,members(src)[0]) as r:
        bs=sample(r,coords,False)
    table=pd.DataFrame(dict(offset=np.arange(-50,51),coverage=np.minimum(
        np.isfinite(dep).mean(axis=(1,2)),np.isfinite(bs).mean(axis=(1,2)))))
    for label,z in [('depth',dep),('intensity',bs)]:
        table[label+'_median'],table[label+'_p90']=measures(z,X,Y)
    for cutoff in [.9,.99]:
        use=table[table.coverage>=cutoff]
        q=use[use.offset==0].iloc[0]
        print('minimum coverage, eligible sections',cutoff,len(use))
        for k in use.columns[2:]:
            others=use.loc[use.offset!=0,k]
            print(k,'target, others p50/p95 and maximum, rank',
                  np.round([q[k],*others.quantile([.5,.95,1])],3),1+int((others>q[k]).sum()))
    centres=coords[:,len(Y)//2,Y.shape[1]//2,:]
    from scipy.spatial import cKDTree
    from inventories import xy
    dist=np.minimum.reduce([cKDTree(xy(db)).query(centres)[0] for db in dbs])
    table['listed']=dist<=100
    print('within 100 m of an inventory',int(table.listed.sum()))
    for width in [7.5,10.,15.,20.]:
        for wing in [25.,35.,40.]:
            a,b=[measures(z,X,Y,width,wing)[0] for z in [dep,bs]]
            select=table.coverage>=.99
            both=(a>=a[50])&(b>=b[50])&select
            print('strip half-width, flank threshold, two ranks and joint exceedances incl target',
                  width,wing,1+int(((a>a[50])&select).sum()),
                  1+int(((b>b[50])&select).sum()),int(both.sum()))
    # Strip location and position along the track before storing diagnostics.
    save=table.drop(columns='offset').assign(target=table.offset.eq(0))
    save.sort_values('depth_median').to_csv(CACHE/'line-comparison.csv',index=False)
    return table


if __name__=='__main__':
    main()

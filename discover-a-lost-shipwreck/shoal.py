"""Check the leading 75-leg steamship pairing against other Donegal data.

The CE04 products can share soundings. This is a test of how the feature
appears in different rasters, not a claim of independent confirmation.
"""
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

from fetch import CACHE,catalog,download
from grids import members,open_member
from inventories import nms,ukho,nearest,gsi
from regional import read_chip
from echoes import patch
from steam import inventory,blind,ranked


def comparison(site,r,z0):
    """Resample two centre-registered 450 m chips on a 10 m grid."""
    z1=read_chip(r,site.x,site.y)
    y,x=np.mgrid[-180:181:10,-180:181:10]
    radius=np.hypot(x,y)
    values=[]
    for z,size in [(z0,site.cell),(z1,np.mean(r.res))]:
        m=len(z)//2
        a=map_coordinates(z,[m+y/size,m+x/size],order=1,cval=np.nan)
        values.append(a)
        centre=a[radius<=55]
        ring=a[(radius>=80)&(radius<=160)]
        print('cell size, shallowest depth within 55 m, median depth 80–160 m',
              np.round([size,-np.nanmax(centre),-np.nanmedian(ring)],3))
    for d in [60,160]:
        keep=(radius<=d)&np.isfinite(values[0]+values[1])
        a,b=[v[keep] for v in values]
        print('radius, n, correlation, RMS difference',
              d,len(a),round(np.corrcoef(a,b)[0,1],3),round(np.sqrt(np.mean((a-b)**2)),3))


def main():
    g,n,u=gsi(),nms(),ukho()
    legs=catalog()
    b,p=inventory(g,u)
    f=blind(['CE04_05'],(g,n,u))
    d,_=ranked(f,b,p)
    q=d[d.ship.eq('CAMBRIA')].iloc[0]
    t=f.loc[q.i]
    print('component length/beam, ship length/beam',
          np.round([t.length,t.beam,b.loc[q.j,'L'],b.loc[q.j,'B']],2))
    print('nearest GSI/NMS/UKHO position in km',
          np.round([nearest(f.loc[[q.i]],db)[0][0]/1000 for db in [g,n,u]],3))
    npoint=n.iloc[nearest(f.loc[[q.i]],n)[1][0]]
    print('NMS source of position',npoint.Source_of_Co_ordinate)
    with np.load(CACHE/'CE04_05-relief.npz') as data:
        z0=data[str(t['rank']-1)]
    for s,field in [('CE04_02','GRID_URL'),('CE04_02','BS_URL'),('CE04_05','BS_URL')]:
        src=download(legs,field,s)
        count=0
        for name in members(src):
            with open_member(src,name) as r:
                a=patch(r,t.x,t.y)
                if a is None or not np.isfinite(a[90,90]):
                    continue
                count+=1
                if field=='GRID_URL':
                    comparison(t,r,z0)
                else:
                    radius=np.hypot(*np.ogrid[-90:91,-90:91])*2.5
                    core=a[radius<25]
                    ring=a[(radius>100)&(radius<160)]
                    print('sheet, central and ring 98th percentiles',name,
                          np.round([np.nanpercentile(v,98) for v in [core,ring]],3))
        print(s,field,'covering sheets',count)


if __name__=='__main__':
    main()

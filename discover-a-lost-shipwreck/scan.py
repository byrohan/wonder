"""Blind positive-relief search. Read inventories only AFTER the search."""
import json
import math
import sys
import time
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from pyproj import Transformer
from rasterio.windows import Window

from fetch import CACHE
from grids import archive, members, open_member, projection

cv2.setNumThreads(1)
TILE = 2048


def smooth(z, size):
    return cv2.blur(z, (size, size), borderType=cv2.BORDER_CONSTANT)


def segment(z, valid, cell):
    """Positive local relief, with a separate short-wavelength test."""
    r = max(3, round(22 / cell))
    k = max(1, round(6 / cell))
    weight = valid.astype('f')
    value = np.where(valid, z, 0).astype('f')
    w = smooth(weight, 2*r+1)
    b = smooth(value, 2*r+1) / np.maximum(w, .001)
    hp = np.where(valid, value - b, 0)
    ws = smooth(weight, 2*k+1)
    detail = np.where(valid, value - smooth(value, 2*k+1) / np.maximum(ws,.001), 0)
    core = (hp > .32) & (ws >= .78) & (w > .72) & valid
    return hp, detail, core


def objects(z, valid, cell, bounds):
    """Features of raised components, with a local background annulus."""
    top, left, bottom, right = bounds
    hp, detail, core = segment(z, valid, cell)
    n, label, stats, centers = cv2.connectedComponentsWithStats(core.astype('uint8'), connectivity=8)
    ok = ((stats[:,4] >= max(3,round(18 / cell**2))) &
          (stats[:,4] <= 9500 / cell**2) &
          (np.maximum(stats[:,2],stats[:,3])*cell < 240) &
          (np.maximum(stats[:,2],stats[:,3])*cell >= 9) &
          (centers[:,0]>=left) & (centers[:,0]<right) &
          (centers[:,1]>=top) & (centers[:,1]<bottom))
    ok[0] = False
    for i in np.flatnonzero(ok):
        x,y,w,h,count = stats[i]
        dy,dx = np.where(label[y:y+h,x:x+w] == i)
        yy = dy+y
        xx = dx+x
        height = hp[yy,xx]
        hi = height.max()
        fine = detail[yy,xx]
        peak = fine.max()
        if hi < .55 or peak < .18:
            continue
        # Tightest enclosing rotated rectangle, including a one-cell width.
        (cx,cy),(a,b),ang = cv2.minAreaRect(np.column_stack((dx,dy)).astype('f'))
        L = (max(a,b)+1)*cell
        B = (min(a,b)+1)*cell
        if L < 10 or B > 95 or L > 245:
            continue
        angle = (ang + (90 if b>a else 0)) % 180
        rad = math.radians(angle)
        along = (dx-cx)*math.cos(rad) + (dy-cy)*math.sin(rad)
        bins = np.clip(((along*cell/L+.5)*8).astype(int),0,7)
        profile = np.bincount(bins, minlength=8)
        top_profile = np.bincount(bins, weights=(height > hi*.32), minlength=8)
        # A rectangular ring outside the component bounds. Subsample for speed.
        d1 = max(1,round(12/cell))
        d2 = max(3,round(64/cell))
        ax,ay = max(0,x-d2),max(0,y-d2)
        bx,by = min(z.shape[1],x+w+d2),min(z.shape[0],y+h+d2)
        sl = np.s_[ay:by:2,ax:bx:2]
        ring = valid[sl].copy()
        inner = np.s_[max(0,y-ay-d1)//2:(y+h+d1-ay+1)//2,max(0,x-ax-d1)//2:(x+w+d1-ax+1)//2]
        ring[inner] = False
        bg = hp[sl][ring]
        if len(bg)<12:
            continue
        rough = np.mean(np.abs(bg))
        hf = np.mean(np.abs(detail[sl][ring]))
        contrast = hi / (.075 + rough)
        edge = peak / (.045 + hf)
        area = count * (cell**2)
        fill = min(area/(L*B),1)
        aspect = L/B
        shape = min(1, aspect/2.8, 10/aspect) * min(1, L/35, 175/L) * min(1,B/8,32/B)
        score = ((contrast * edge)**.5 * (shape*fill)**.5 *
                 min(1,float((height>.32*hi).sum())*cell**2/75)**.5)
        yield dict(col=x+cx,row=y+cy,depth=-np.median(z[yy,xx]),length=L,beam=B,
                   angle=angle,aspect=aspect,area=area,fill=fill,hi=hi,mean=height.mean(),
                   spread=height.std(),peak=peak,rough=rough,hf=hf,contrast=contrast,
                   edge=edge,bg_max=bg.max(),bg_min=bg.min(),cover=valid[sl].mean(),
                   pointiness=hi/height.mean(),regularity=profile.std()/profile.mean(),
                   support=(top_profile>0).mean(),density=top_profile.sum()/count,
                   score=score)


def blocks(r):
    cell = np.mean(r.res)
    margin = math.ceil(260/cell)
    for y in range(0,r.height,TILE):
        for x in range(0,r.width,TILE):
            i,j = max(0,y-margin), max(0,x-margin)
            h,w = min(TILE,r.height-y),min(TILE,r.width-x)
            b,t = min(y+h+margin,r.height),min(x+w+margin,r.width)
            z = r.read(1,window=Window(j,i,t-j,b-i),out_dtype='float32')
            good = (z < -.2) & (z > -500)
            if r.nodata is not None:
                good &= z != r.nodata
            bounds = (y-i,x-j,y-i+h,x-j+w)
            yield i,j,z,good,bounds


def scan(r, survey, name):
    if not (1 < min(r.res) <= max(r.res) < 11):
        raise ValueError(f"Check grid units for {name}")
    transform = Transformer.from_crs(projection(r), 32629, always_xy=True)
    n, rows = 0, []
    for i,j,z,valid,box in blocks(r):
        y,x,b,t = box
        k = valid[y:b,x:t].sum()
        if k == 0:
            continue
        n += int(k)
        for row in objects(z,valid,np.mean(r.res),box):
            col, line = row.pop('col')+j, row.pop('row')+i
            X,Y = r.transform * (col+.5,line+.5)
            X,Y = transform.transform(X,Y)
            rows.append(dict(survey=survey,grid=name,x=X,y=Y,cell=np.mean(r.res),**row))
    return rows,dict(survey=survey, grid=name, cells=n,
                     km2=n*np.prod(r.res)/1e6, proposals=len(rows))


def run(survey):
    start=time.monotonic()
    source=archive(survey)
    rows=[]
    stats=[]
    for name in members(source):
        print("Scanning",name,flush=True)
        with open_member(source,name) as r:
            if max(r.res)>10.99:
                print("Excluding coarse sheet", name, r.res, flush=True)
                continue
            a,b=scan(r,survey,name)
            rows.extend(a)
            stats.append(b)
            print(b,round(time.monotonic()-start,1),"s",flush=True)
    if not stats:
        raise ValueError("No usable sheet")
    pd.DataFrame(rows, columns=None if rows else ["survey","grid","x","y","score"]).to_csv(CACHE / f"{survey}.csv", index=False)
    (CACHE / f"{survey}.json").write_text(json.dumps(stats,indent=2))


if __name__ == '__main__':
    for survey in sys.argv[1:]:
        run(survey)

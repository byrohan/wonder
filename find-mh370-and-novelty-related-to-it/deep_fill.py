"""Overlay every enclosed deep-tow zero pixel against the other three products."""
from contextlib import ExitStack
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from deep_gaps import native,GEOD,TARGET
from fetch_sonar import NAMES
from sources import DATA,OUT
from sonar import native_valid

def overlay(d,sensors):
    a,b,lab=native(d)
    w=d.width+2
    row=a//w-1
    lo=a%w-1
    hi=lo+b-a
    # Identify all centres inside a zero run away from the exterior.
    sel=np.flatnonzero(lab!=0)
    size=np.bincount(lab,b-a).astype(int)
    out=np.zeros((lab.max()+1,8),np.int64)
    names=list(sensors)
    assert names==['auv','dhj','gophoenix']
    transforms={}
    for k,ds in sensors.items():
        assert ds.crs==d.crs and ds.transform.b==ds.transform.d==0
        t=(~ds.transform)*d.transform
        transforms[k]=(np.floor(t.a*(np.arange(d.width)+.5)+t.c).astype(int),
                       np.floor(t.e*(np.arange(d.height)+.5)+t.f).astype(int))
    # Process by geographic tile for locality.
    rows=row[sel]
    for top in range(0,d.height,1024):
        u,v=np.searchsorted(rows,[top,top+1024])
        pieces=sel[u:v]
        if not len(pieces): continue
        for left in range((lo[pieces].min()//2048)*2048,hi[pieces].max(),2048):
            ix=pieces[(lo[pieces]<left+2048)&(hi[pieces]>left)]
            if not len(ix): continue
            first,last=np.maximum(lo[ix],left),np.minimum(hi[ix],left+2048)
            ln=last-first
            n=ln.sum()
            pixel=np.repeat(first-(np.cumsum(ln)-ln),ln)+np.arange(n)
            i=np.repeat(ix,ln)
            hit=np.zeros(n,np.uint8)
            for bit,(kind,ds) in enumerate(sensors.items()):
                cx,cy=transforms[kind]
                c,r=cx[pixel],cy[row[i]]
                ok=(c>=0)&(c<ds.width)&(r>=0)&(r<ds.height)
                if not ok.any(): continue
                x,y=c[ok],r[ok]
                win=Window(x.min(),y.min(),x.max()-x.min()+1,y.max()-y.min()+1)
                raw=ds.read(1,window=win)
                hit[ok]|=native_valid(raw[y-win.row_off,x-win.col_off],kind).astype(np.uint8)<<bit
            ids,mults=np.unique(lab[i]*8+hit,return_counts=True)
            out.ravel()[ids]+=mults
    assert np.array_equal(out[1:].sum(axis=1),size[1:])
    records=pd.DataFrame(dict(native_id=np.arange(1,len(size)),pixels=size[1:],unfilled=out[1:,0],
                           **{name:out[1:,(np.arange(8)&(1<<bit))>0].sum(axis=1)
                              for bit,name in enumerate(names)}))
    return records

def run():
    with ExitStack() as stack:
        layers={k:stack.enter_context(rasterio.open(DATA/(k+'.tif'))) for k in NAMES}
        d=layers.pop('deeptow')
        f=overlay(d,layers)
    geo=pd.read_csv(OUT/'deep_gaps.csv')
    full=pd.merge(geo,f,on=['native_id','pixels'],validate='one_to_one')
    assert len(full)==len(geo)
    full['filled_fraction']=1-full.unfilled/full.pixels
    full.to_csv(OUT/'deep_fill.csv',index=False,float_format='%.7f')
    print(full[['native_rank','pixels','unfilled','auv','dhj','gophoenix','filled_fraction']].head(22).round(4).to_string(index=False))
    rows=[]
    for n in [1,5,10,20,50,100,200,400,1000,2000,4000,8000,10000,20000,30000]:
        g=f[f.pixels>=n]
        rows.append(dict(min_pixels=n,components=len(g),pixels=g.pixels.sum(),no_other=(g.unfilled==g.pixels).sum(),
                  no_auv=(g.auv==0).sum(),at_least_90=(g.unfilled<=.1*g.pixels).sum(),complete=(g.unfilled==0).sum(),
                  unfilled=g.unfilled.sum(),no_auv_pixels=g[g.auv==0].pixels.sum()))
    print(pd.DataFrame(rows).to_string(index=False))
    pd.DataFrame(rows).to_csv(OUT/'deep_totals.csv',index=False)

if __name__=='__main__':
    run()

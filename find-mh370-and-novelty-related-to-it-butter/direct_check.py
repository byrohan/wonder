"""Full pixel-centre audit on three fixed, rounded records queries and controls."""
import json
import numpy as np
import pandas as pd
import shapely as sh
from rasterio.windows import Window
from scipy.spatial import cKDTree
from quality_control import segments,P,B,G
from grid import open_all
from corridor import chart,linear
from visibility import R
from survey_arc import closest,ga
from contacts import arc
# Selected inside the longer intervals in stretches.csv. Distances in UTM 46S.
segments_km=[(0,48),(.4,5.4),(1,35)]
def rectangle(seg,a,b,shift=0,halfwidth=100):
    u,v=linear(np.array([a,b]),seg)
    ne=(v-u)/np.linalg.norm(v-u);nw=ne[::-1]*[-1,1]
    start=u+shift*nw;end=v+shift*nw
    box=sh.Polygon([start+halfwidth*nw,start-halfwidth*nw,end-halfwidth*nw,end+halfwidth*nw])
    return start,end,ne,nw,box
def read(da,seg,a,b):
    # Every native centre within 100m cross track of a given interval, no 5 m resampling.
    # For alternative layers check a larger padding, including rounded ends.
    start,end,ne,nw,box=rectangle(seg,a,b)
    counts={};mins={}
    for k,t in da.items():
        nz=0;tot=0;best=1000.
        for i in np.arange(0,b-a,2000):
            j=min(i+2000,b-a)
            pad=1100 if k!='gp' else 155
            corners=B(*np.stack((start+i*ne,start+j*ne)).T)
            x,y=corners
            r,c=t.index(x.min()-pad/80000,y.max()+pad/80000)
            s,d=t.index(x.max()+pad/80000,y.min()-pad/80000)
            r,c=max(0,r),max(0,c); s,d=min(s+1,t.height),min(d+1,t.width)
            if s<=r or d<=c:continue
            w=t.read(1,window=Window(c,r,d-c,s-r))
            good=(w>0)&(w<256)
            yy,xx=np.indices(w.shape).reshape(2,-1) if k=='gp' else np.nonzero(good)
            if not len(xx):continue
            px,py=P(*(t.transform*(xx+c+.5,yy+r+.5)))
            sx,sy=px-start[0],py-start[1]
            l=sx*ne[0]+sy*ne[1]
            h=np.abs(sx*nw[0]+sy*nw[1])
            ok=(l>=i)&(l<j)&(h<=100)
            nz+=int(good[yy[ok],xx[ok]].sum())
            if k=='gp':tot+=int(ok.sum())
            else:
                best=min(best,np.min(np.hypot(h,np.maximum(0,np.maximum(-l,l-(b-a))))))
        counts[k]=nz
        if k=='gp':counts['total']=tot
        else:mins['min_'+k+'_cap1000_m']=best
    return {**counts,**mins}
def main():
    trace=sh.transform(chart(),P,interleaved=False)
    da=open_all()
    rows=[];features=[];ctrl=[]
    for idx,((a,b),seg) in enumerate(zip(segments_km,segments),1):
        a*=1000;b*=1000
        p,q,ne,nw,box=rectangle(seg,a,b)
        r=read(da,seg,a,b)
        x,y=B(*p);u,v=B(*q)
        r.update(id='L'+str(idx),from_lon=x,from_lat=y,to_lon=u,to_lat=v,
                 length_km=(b-a)/1000,trace_m=box.distance(trace))
        coords=np.linspace(p,q,int((b-a)/500)+1)
        for name,poly in [('GA',ga()),('reference',arc())]:
            nm=np.array([abs(closest(poly,B(*pt)))/1852 for pt in coords])
            r[name+'_min_nm']=nm.min();r[name+'_max_nm']=nm.max()
        print(r,flush=True)
        rows.append(r)
        features.append(dict(type='Feature',geometry=sh.geometry.mapping(sh.orient_polygons(sh.transform(sh.segmentize(box,100),B,interleaved=False))),properties={**r,'meaning':'200 m wide records query from R6. Not an operational polygon, search gap or wreck location.'}))
        # Matched controls. Compare a grid every 25 m along and 10 m across with 16 relocated strips.
        for shift in [0]+[s*i*1600 for i in range(1,9) for s in (-1,1)]:
            main=alt=total=0
            for z in np.arange(a,b,2000):
                pts=linear(np.arange(z+12.5,min(z+2000,b),25),seg)[:,None,:]+(shift+np.arange(-100,101,10))[None,:,None]*nw
                xx,yy=B(*pts.reshape(-1,2).T)
                from grid import take
                vals={k:take(t,xx,yy) for k,t in da.items()}
                gp=vals['gp']>0
                main+=int(gp.sum());total+=len(xx)
                alt+=int(((vals['tow']>0)|(vals['dhj']>0)|(vals['auv']>0)).sum())
            ctrl.append(dict(id=r['id'],shift_m=shift,n=total,gp=main,other=alt))
    pd.DataFrame(rows).to_csv(R/'requests.csv',index=False,float_format='%.7f')
    print(pd.DataFrame(ctrl).groupby('shift_m').sum(numeric_only=True))
    pd.DataFrame(ctrl).to_csv(R/'parallel.csv',index=False)
    (R/'query.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features),indent=1)+'\n')
if __name__=='__main__':main()

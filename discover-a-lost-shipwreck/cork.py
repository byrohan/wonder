"""Check the strongest unlisted Cork return against the survey's mapped wrecks."""
import json
import numpy as np
import pandas as pd
import shapely as sh
from scipy.spatial import cKDTree
from collections import Counter

from acoustic import BASE
from echoes import extract_bs
from fetch import CACHE,get
from inventories import gsi,nms,ukho,nearest,xy
from losses import history
from regional import tag
from substrate import classes,legend,download

KEY='CV13_02'


def tracks():
    url=BASE+'TracklinesFeatureService/MapServer/18/query'
    params=dict(where="Survey='CV13_02'",outFields='Survey,Simrad_No,Line_Type,Line_Headi',
                returnGeometry='true',outSR=32629,f='json',maxAllowableOffset=2)
    p=get('lines-cork.json',url,params)
    data=json.loads(p.read_bytes())['features']
    lines=[sh.MultiLineString(q['geometry']['paths']) for q in data]
    segments=[sh.LineString(v) for q in data for v in q['geometry']['paths'] if len(v)>1]
    return lines,segments


def line_test(sites,lines,segments):
    pts=sh.points(xy(sites))
    tree=sh.STRtree(lines)
    i,j=tree.query(pts,predicate='dwithin',distance=100.)
    n=np.bincount(i,minlength=len(sites))
    short=np.bincount(i[sh.length(lines)[j]<1000],minlength=len(sites))
    seg=np.array(segments)[sh.STRtree(segments).nearest(pts)]
    d=sh.distance(seg,pts)
    m=sh.line_locate_point(seg,pts)
    start=sh.line_interpolate_point(seg,np.maximum(0,m-80))
    end=sh.line_interpolate_point(seg,m+80)
    ang=np.rad2deg(np.arctan2(sh.get_y(start)-sh.get_y(end),
                              sh.get_x(end)-sh.get_x(start)))%180
    diff=abs((sites.angle.to_numpy()-ang+90)%180-90)
    return pd.DataFrame(dict(near=n,short=short,d=d,angle=diff))


def main():
    g,n,u=gsi(),nms(),ukho()
    f=tag(pd.read_csv(CACHE/(KEY+'.csv')),(g,n,u))
    g=g[g.survey_id.str.contains(KEY,na=False)]
    t=f[f.dm>200].iloc[0]
    p=f.loc[[t.name]]
    print('length, width, relief, depth and nearest three inventories (km)',
          np.round([t.length,t.beam,t.hi,t.depth,t.dg/1e3,t.dn/1e3,t.du/1e3],3))
    h=history(u)
    print('UKHO positions in notes, nearest in km',len(h),round(nearest(p,h)[0][0]/1e3,3))
    lines,segs=tracks()
    print('acquisition line records',len(lines))
    known=g.copy()
    known['angle']=0.  # Only count nearby tracks for the catalogue controls.
    ck=line_test(known,lines,segs)
    print('credited site centres, nearby lines and short lines',
          len(ck),Counter(ck.near),Counter(ck.short))
    cmp=line_test(p,lines,segs)
    print('unlisted result',cmp.round(3).to_string(index=False))
    for name,b in [('all',f),('screened',f[(f.hi>=1.2)&(f.aspect>=1.8)&(f.length>=20)])]:
        q=line_test(b,lines,segs)
        print(name,'components, within 15 m and 2 degrees of a line',
              len(b),int(((q.d<=15)&(q.angle<=2)).sum()))
    d=np.hypot(f.x-t.x,f.y-t.y)
    ang=abs((f.angle-t.angle+90)%180-90)
    for radius in [500,1000,2000]:
        ok=(f.aspect>1.8)&(f.length>=20)&(d<=radius)&(d>=10)&(f.hi>=1.2)
        print(radius,'m, elongated components and aligned within 15 deg',ok.sum(),(ok&(ang<15)).sum())
    bs=extract_bs(KEY,p)[str(t.name)]
    r=np.hypot(*np.ogrid[-90:91,-90:91])*2.5
    print('central and ring 98th percentiles',
          np.round([np.nanpercentile(bs[m],98) for m in [r<25,(r>100)&(r<160)]],2))
    c=(np.round(xy(p)[0]/10000)*10000).astype(int)
    fn=download(5,c)
    print('substrate',classes(fn,legend(),c,p).category.iloc[0])
    controls=classes(fn,legend(),c,gsi())
    print('local controls',controls.category.value_counts().to_dict())


if __name__=='__main__':
    main()

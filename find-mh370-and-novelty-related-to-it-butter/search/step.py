"""Fit opposite-edge features independently in native (unsmoothed) pixel centres."""
from .blank import *
from pathlib import Path
import json,shapely
from shapely import geometry as sg
from scipy.spatial import ConvexHull,distance
from pyproj.enums import TransformDirection
def slices(step=10,shift=0,lo=410,hi=600,level='median'):
    u,v,z,m=extract()
    bounds=np.arange(-700+shift,300+shift+.01,step)
    x=(bounds[:-1]+bounds[1:])/2
    edge=[];other=[];outer=[]
    for a,b in zip(bounds[:-1],bounds[1:]):
        cell=(v>=a)&(v<b)
        edge.append(u[cell&m].min())
        for vals,l,h in [(other,lo,hi),(outer,675,825)]:
            q=z[cell&(u>=l)&(u<h)]
            assert len(q)
            vals.append(np.median(q) if level=='median' else np.mean(q))
    return x,np.array(edge),np.array(other),np.array(outer)
def interval(x,y,trend=True):
    # Fit a common linear trend and one rectangular step. All intervals that span
    # 80–500m and leave at least 50m on each side are tested by least squares.
    xn=(x-x.mean())/(x[-1]-x[0]);n=len(x)
    baseline=np.column_stack((xn,np.ones(n)))if trend else np.ones((n,1))
    res=y-baseline@np.linalg.lstsq(baseline,y,rcond=None)[0]
    h,k=np.triu_indices(n,k=1)
    ok=(x[h]-x[0]>=50)&(x[-1]-x[k]>=50)&(x[k]-x[h]>=80)&(x[k]-x[h]<=500)
    h=h[ok];k=k[ok]
    mat=((np.arange(n)[None,:]>=h[:,None])&(np.arange(n)[None,:]<k[:,None])).astype(float)
    Q=np.linalg.qr(baseline)[0]
    mat-=mat@Q@Q.T
    size=(mat**2).sum(1)
    height=(mat@res)/size
    reduction=height**2*size/np.sum(res**2)
    j=np.argmax(reduction);half=(x[1]-x[0])*.5
    return dict(lo=x[h[j]]-half,hi=x[k[j]]-half,centre=(x[h[j]]+x[k[j]])*.5-half,
                width=x[k[j]]-x[h[j]],height=height[j],r2gain=reduction[j])
def study():
    ref=[];out=[]
    # Reuse native points, since extract reads a separate full window.
    for step in [10,20,5]:
        for shift in [0,step*.5]:
            for l,h in [(410,600),(410,500),(500,600)]:
                for method in ('median','mean'):
                    x,a,b,c=slices(step,shift,l,h,method)
                    for trend in (True,False):
                        row=dict(bin_m=step,start=shift,near=l,far=h,stat=method,trend=int(trend))
                        for name,d in [('edge',a),('code',b),('delta',b-c)]:
                            s=interval(x,d,trend)
                            row.update({name+'_'+k:v for k,v in s.items()})
                        if not out:
                            pd.DataFrame(dict(cross_m=x,sw_edge_m=a,ne_median=b,ne_background=c)).to_csv(R/'southern_slices.csv',index=False,float_format='%.3f')
                        out.append(row)
    df=pd.DataFrame(out)
    df.to_csv(R/'southern_fits.csv',index=False,float_format='%.4f')
    print(df.iloc[0].to_string())
    for col in ['edge_centre','edge_width','edge_height','code_centre','code_width','delta_centre','delta_width']:
        print(col,np.round(np.percentile(df[col],[0,50,100]),2))
    return df
def upper():
    p=Path('results/MH370-records.geojson')
    data=json.loads(p.read_text())['features']
    s=sg.shape(next(f['geometry'] for f in data if f['properties']['code']=='S'))
    lon,lat=SITES[7]
    f=local(lon,lat)
    g=shapely.transform(s,f.transform,interleaved=False)
    hull=np.array(g.convex_hull.exterior.coords)
    diam=distance.pdist(hull).max()
    theta=gc()[round(pix(lon,lat)[0]),3]
    along=hull@np.array([np.sin(theta),np.cos(theta)])
    span=np.ptp(along)
    print('projection area, diameter, length',g.area,diam,span)
    records=[]
    for width in [100,150,260,300,400]:
        for name,mag in [('any straight',diam),('arc',span),('15 deg',span/np.cos(np.deg2rad(15))),('30 deg',span/np.cos(np.deg2rad(30)))]:
            # Straight strip, or a single arc-aligned band with bounded transverse width.
            # For the angle cases assume one crossing per cross-section.
            maxarea=min(width*mag,g.area)
            records.append(dict(width=width,case=name,gap_area=g.area,bound_m=mag,inside_max_m2=maxarea,outside_min_m2=g.area-maxarea,outside_min_pct=100*(1-maxarea/g.area)))
    df=pd.DataFrame(records)
    df.to_csv(R/'southern_bound.csv',index=False,float_format='%.4f')
    print(df[df.width==150].round(3).to_string(index=False))
if __name__=='__main__':
    import functools
    extract=functools.lru_cache()(extract)
    study();upper()

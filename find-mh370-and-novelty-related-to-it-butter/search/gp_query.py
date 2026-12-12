"""Locate a compact part of the R6 trace where the original records are especially informative."""
from .gp_layout import *
from quality_control import segments
from direct_check import rectangle,read,segments_km
from grid import open_all
from survey_arc import ga,closest
from contacts import arc
from shiplegs import segments as voyages
from corridor import chart
import shapely as sh
import json
def lines():
    out=[]
    for trip,times,xy,h,kn,ok in voyages():
        p=np.column_stack(P.transform(*xy.T))
        ls=sh.linestrings(np.stack([p[:-1],p[1:]],axis=1))
        out.append((trip,times,ok,ls))
    return out
def nearest(box,p):
    out=[]
    for trip,times,ok,ls in p:
        dist=np.where(ok,sh.distance(box,ls),np.inf)
        j=int(np.argmin(dist))
        out.append([dist[j],trip,str(times[j]),str(times[j+1])])
    return sorted(out)
def nc(start,end):
    v=(np.array([start,end])-ZERO)@NW
    delta=posline(13)-v
    assert np.min(delta)>0 and np.max(delta)<800
    return min(delta),max(delta)
def units():
    tr=lines()
    records=pd.read_csv('results/visibility/trace_distances.csv')
    out=[]
    for k,((a,b),seg)in enumerate(zip(segments_km,segments),1):
        for u in np.arange(a,b):
            p,q,ne,nw,box=rectangle(seg,u*1000,(u+1)*1000)
            r=records[(records.segment==k)&records.metre.between(u*1000-13,(u+1)*1000+13)]
            lo,hi=nc(p,q)
            d,trip,t0,t1=nearest(box,tr)[0]
            out.append(dict(segment=k,start_km=u,end_km=u+1,se_min_m=lo,se_max_m=hi,near_limit_m=800-hi,
                        reach_limit_m=600-hi,other_bound_m=r.other_m_cap1600.min()-13,ship_box_m=d,trip=trip,utc=t0))
    return pd.DataFrame(out)
def valid(z,extra=150,reach=1000,ship=5000,layer=1500):
    bound=100+extra
    return ((z.se_max_m+bound<800)&(z.se_max_m+bound<reach)&(z.se_max_m+bound<1600-reach)&
            (z.other_bound_m>=layer)&(z.ship_box_m>=ship))
def group(z,ok):
    return [a for _,a in z[ok].groupby((~ok).cumsum()[ok].astype(str)+'-'+z[ok].segment.astype(str))]
def analyze():
    z=units()
    z['pass_primary']=valid(z)
    z.to_csv(R/'gp_km.csv',index=False,float_format='%.4f')
    rows=[]
    for extra in [0,50,100,125,140,150,160,175,200,225,250,300,400]:
        for reach in [900,1000,1100]:
            for ship in [0,5000,7000]:
                for layer in [0,1500]:
                    ok=valid(z,extra,reach,ship,layer)
                    parts=group(z,ok)
                    intervals=' '.join([f'L{g.segment.iloc[0]}_{g.start_km.min():g}-{g.end_km.max():g}'for g in parts])
                    rows.append(dict(extra_m=extra,reach_m=reach,ship_m=ship,layer_m=layer,total_km=ok.sum(),longest=max([len(a)for a in parts]+[0]),intervals=intervals))
    b=pd.DataFrame(rows);b.to_csv(R/'gp_stress.csv',index=False)
    print(b[(b.reach_m==1000)&(b.ship_m==5000)&(b.layer_m==1500)].to_string(index=False))
    print(z[z.pass_primary].round(1).to_string(index=False))
    return z
def report(z):
    a=max(group(z,z.pass_primary),key=len);k=int(a.segment.iloc[0])
    d0,d1=a.start_km.min()*1000,a.end_km.max()*1000
    seg=segments[k-1];p,q,ne,nw,box=rectangle(seg,d0,d1)
    shape=sh.orient_polygons(sh.transform(sh.segmentize(box,100),BACK.transform,interleaved=False))
    layers=open_all()
    b=read(layers,seg,d0,d1)
    for s in layers.values():s.close()
    tr=lines();later=nearest(box,tr)
    results=pd.DataFrame(later,columns=['distance_m','voyage','begin_utc','end_utc'])
    results.to_csv(R/'gp_query_voyages.csv',index=False,float_format='%.2f')
    a,b1=nc(p,q)
    x,y=BACK.transform(*p);s,t=BACK.transform(*q)
    lon,lat=BACK.transform(*((p+q)/2))
    b.update(id='Q13',origin='L'+str(k),start_km=d0/1000,end_km=d1/1000,from_lon=x,from_lat=y,to_lon=s,to_lat=t,lon=lon,lat=lat,
        length_km=(d1-d0)/1000,width_m=200,area_grid_km2=box.area/1e6,se_min_m=a,se_max_m=b1,extra_limit_m=500-b1,
        other_centre_min_m=float(z.loc[z.pass_primary,'other_bound_m'].min()),ship_box_m=later[0][0],
        oi2018_m=sh.transform(chart(),P.transform,interleaved=False).distance(box))
    for label,ref in [('GA',ga()),('reference',arc())]:
        v=np.array([closest(ref,BACK.transform(*pt))/1852 for pt in np.linspace(p,q,33)])
        b[label+'_lo_nm']=v.min();b[label+'_hi_nm']=v.max()
    b['interpretation']='Derived records window within the R6 trace. Request Z2L13, 11, 15 and all infill. Neither an official polygon nor evidence of an unsearched area.'
    print(b)
    f=dict(type='Feature',properties=b,geometry=sh.geometry.mapping(shape))
    (R/'gp_query.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=[f]),indent=1)+'\n')
if __name__=='__main__':report(analyze())

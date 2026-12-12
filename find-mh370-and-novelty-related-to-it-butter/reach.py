"""Which strip of the native southern hole lies out of reach of neighbouring tracks?"""
import numpy as np, shapely
from shapely.geometry import LineString
from grid import SITES,GEOD,open_all,local
from contacts import arc
from survey_arc import closest,ga,smooth
from lines import points,envelope,write

def cells():
    ds=open_all()['tow']
    row,col=ds.index(*SITES[7])
    z=ds.read(1,window=((row-350,row+350),(col-350,col+350)))
    r,c=np.where(z==0)
    assert len(r)==34228
    assert r.min()>0 and c.min()>0 and r.max()<699 and c.max()<699
    x,y=ds.transform*(c+col-350+.5,r+row-350+.5)
    return np.c_[x,y]
def densify(line):
    # Local chord length < 1 km in an azimuthal equidistant plane.
    q=line[(line[:,1]>-41)&(line[:,1]<-34)]
    steps=[]
    for a,b in zip(q,q[1:]):
        n=int(GEOD.inv(*a,*b)[2]/900)
        steps.append(a)
        if n:steps.extend(GEOD.npts(*a,*b,n))
    return np.vstack([steps,q[-1]])
def model(name,line,xy):
    ctrl=points()
    for r in ctrl:r['offset']=closest(line,(r['lon'],r['lat']))
    project=local(*SITES[7]).transform
    path=LineString(np.c_[*project(*densify(line).T)])
    pixels=shapely.points(np.c_[*project(*xy.T)])
    x=shapely.distance(pixels,path)
    q=closest(line,SITES[7])
    # Independent pointwise geodesic minimisations at decimated samples.
    err=max(abs(closest(line,p)-d)for p,d in zip(xy[::211],x[::211]))
    print(name,'offset',round(q,3),'NW beyond 20 NM',sum(x>20*1852),'max discrepancy',round(err,5),flush=True)
    assert err<.1
    return ctrl,x,q,err
def run():
    xy=cells()
    u,v=local(*SITES[7]).transform(*xy.T)
    theta=np.radians(55)
    along=u*np.sin(theta)+v*np.cos(theta)
    across=u*np.cos(theta)-v*np.sin(theta)
    bins=[]
    for z in range(-750,351,25):
        a=along[abs(across-z)<12.5]
        if a.size:bins.append(dict(se_m=z,sw_m=round(a.min(),2),ne_m=round(a.max(),2)))
    write('south_step',bins)
    g=ga()
    g=g[(g[:,1]>-41)&(g[:,1]<-35)]
    pts=np.vstack([np.linspace(a,b,501,endpoint=False)for a,b in zip(g,g[1:])])
    line=LineString(np.c_[*local(*SITES[7]).transform(*pts.T)])
    dis=shapely.distance(shapely.points(u,v),line)
    print('lon/lat interpolation',sum(dis>20*1852))
    rows=[]; arctest=[]; cross={}
    for tag,curve in [('nominal',arc()),('GA',ga()),('smooth',smooth(ga()))]:
        controls,x,q,err=model(tag,curve,xy)
        arctest.append(dict(arc=tag,point_m=round(q,4),min_m=round(x.min(),4),max_m=round(x.max(),4),
          nw_of_20nm=(x>20*1852).sum(),n=len(x),test_max_error_m=round(err,6)))
        for st in [(1600,1800),(1600,2000),(1700,1700)]:
            for e in [100,150,200,250,300,500]:
                for add in [100,150,250,500]:
                    env=envelope(controls,e,step=st)
                    if env is None:continue
                    low,high=env
                    # Largest possible 21 and smallest possible 23 are worst
                    # for unique dependence on 22. Apply another local allowance
                    # beyond the uncertainty already permitted at the controls.
                    clearance=np.minimum(x-high[20],low[22]-x)-add
                    ref=min(q-high[20],low[22]-q)-add
                    worst22=np.maximum(x-low[21],high[21]-x)+add
                    for rad in [900,1000,1110]:
                        unique=clearance>rad
                        confident=worst22<=rad
                        key=(st,e,add,rad)
                        if key not in cross:cross[key]=[unique.copy(),confident.copy()]
                        else:
                            cross[key][0]&=unique
                            cross[key][1]&=confident
                        rows.append(dict(arc=tag,step_lo=st[0],step_hi=st[1],control_m=e,local_m=add,range_m=rad,
                            point_margin=round(ref-rad,2),neither_flank=unique.sum(),all_line22=confident.sum(),
                            both=(unique&confident).sum()))
    joint=[]
    for (st,e,add,rad),(a,b) in cross.items():
        joint.append(dict(step_lo=st[0],step_hi=st[1],control_m=e,local_m=add,range_m=rad,n=len(a),
                     neither_flank=a.sum(),all_line22=b.sum(),both=(a&b).sum()))
        if e==add and st==(1600,1800):print(joint[-1])
    write('reach_scenarios',rows)
    write('reach_joint',joint)
    write('reach_arc',arctest)
if __name__=='__main__':run()

"""Geodesic and ECEF tests of R32–33 and refit R34 with GA's survey arc."""
import numpy as np, json
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
from blocks import corners
from grid import GEOD,SITES
from contacts import public,arc
from lines import points,envelope,nearest,encode,write
URL='https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0/query?where=1%3D1&outFields=%2A&outSR=4326&f=geojson'

def ga():
    p=public('ga_arc.json',URL,'5932f92aa73d53a8bd10e8cc1330416d1c6fb1fad4efdff62ecbe8f64dd79f69')
    return np.array(json.loads(p.read_text())['features'][0]['geometry']['coordinates'])

def closest(a,xy):
    """Find closest geodesic segment on the continuous polyline, using distance lower bound."""
    x,y=xy
    _,_,d=GEOD.inv(np.full(len(a),x),np.full(len(a),y),a[:,0],a[:,1])
    az,_,length=GEOD.inv(*a[:-1].T,*a[1:].T)
    best=d.min()
    pt=a[d.argmin()]
    for i in np.flatnonzero((d[1:]+d[:-1]-length)*.5<=best):
        def at(s):return GEOD.fwd(*a[i],az[i],float(s))[:2]
        def fn(s):return GEOD.inv(x,y,*at(s))[2]
        opt=minimize_scalar(fn,bounds=(0,length[i]),method='bounded',options={'xatol':.001})
        if opt.fun<best:best,pt=opt.fun,at(opt.x)
    return np.copysign(best,pt[0]-x)

def smooth(a):
    b=a[(a[:,1]<-26)&(a[:,0]>80)]
    b=b[np.argsort(b[:,1])]
    y=np.arange(b[0,1],b[-1,1],.01)
    return np.c_[CubicSpline(b[:,1],b[:,0])(y),y]

def timing(a, published=True):
    # Compute WGS84 cartesian coordinates directly, then use R14 or linear Ashton constants.
    l,p=np.radians(a.T)
    f=1/298.257223563
    e2=f*(2-f)
    N=6378137/np.sqrt(1-e2*np.sin(p)**2)
    h=40000*.3048
    x=(N+h)*np.cos(p)
    xyz=np.c_[x*np.cos(l),x*np.sin(l),((1-e2)*N+h)*np.sin(p)]
    if published:
        s=np.array([18178354.271950262,38050848.0648473,393043.6546171822])
        return (np.linalg.norm(xyz-s,axis=1)-37861969.395204665)*2e6/299792458
    sat=(np.array([18177.5,38051.7,440.0])*31+np.array([18178.4,38050.8,390.5])*569)*(1000/600)
    perth=1000*np.array([-2368.8,4881.1,-3342.0])
    tau=2e6*(np.linalg.norm(xyz-sat,axis=1)+np.linalg.norm(perth-sat))/299792458
    return tau-495679-18400

def run():
    a,b=ga(),arc()
    rows=[]
    for label,m in [('ga',a),('model',b)]:
        t=timing(m)
        sel=(m[:,1]>=-40)&(m[:,1]<=-32)
        print(label,sel.sum(),t[sel].min(),t[sel].max(),(~sel).sum(),np.max(abs(t[~sel]-round(np.median(t[sel])))),abs(t).max())
        print('max difference from simple interpolation (us)',np.max(abs(t-timing(m,False))))
        for key,v in [('segments',m),('spline',smooth(m))]:
            errs=[]
            for (n,s),xy in corners().items():
                q=closest(v,xy)/1852
                err=q-(20 if s=='NW' else -30)
                rows.append(dict(arc=label,method=key,divider=n,side=s,offset_nm=round(q,6),error_nm=round(err,6)))
                errs.append(abs(err))
            print(label,key,'min/med/max NM',np.round([min(errs),np.median(errs),max(errs)],6))
            print('sites NM',np.round([closest(v,xy)/1852 for xy in SITES.values()],6))
    write('survey_arc',rows)
    out=[]
    for key,m in [('model',b),('ga',a),('ga_smooth',smooth(a))]:
        pts=points()
        q=closest(m,SITES[7])
        shift=[q]
        for r in pts:
            v=closest(m,(r['lon'],r['lat']))
            shift.append(v-r['offset'])
            r['offset']=v
        print(key,'south',q,'change at controls',min(shift[1:]),max(shift[1:]))
        for extra in [150,300,500,750]:
            e=envelope(pts,extra)
            lo,hi=e
            row=dict(arc=key,extra_m=extra,nearest=encode(nearest(e,q)),south_m=round(q,2),min22_m=round(lo[21],2),
                     max22_m=round(hi[21],2),margin21_m=round(q-np.mean(hi[20:22]),2),margin23_m=round(np.mean(lo[21:23])-q,2))
            print(row)
            out.append(row)
    write('line_refit',out)
if __name__=='__main__':run()

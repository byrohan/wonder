"""Verify field integration and compare errors on observed drifter displacements."""
from io import BytesIO
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator

from acquire import buoys
from drift import *


def pairs(d0,d1):
    df=pd.read_csv(BytesIO(buoys()),skiprows=[1],dtype={'ID':str})
    df['date']=pd.to_datetime(df.time,utc=True).dt.tz_localize(None)
    t0,t1=[pd.Timestamp(ORIGIN)+pd.Timedelta(d,'D') for d in [d0,d1]]
    a=df[df.date==t0]
    a=a[a.longitude.between(71,107)&a.latitude.between(-36.75,-17)]
    b=df[df.date==t1][['ID','longitude','latitude']]
    m=a.merge(b,on='ID',suffixes=['','_final'],validate='1:1')
    loss=pd.to_datetime(m.drogue_lost_date,utc=True,errors='coerce').dt.tz_localize(None)
    m['state']=np.select([loss<t0,loss>t1,loss.isna()],['off','on','unknown'],default='changing')
    return m


def evaluate():
    q=[]
    for t0,t1 in [(21.25,24.25),(0,21.25),(0,24.25)]:
        m=pairs(t0,t1)
        a=m[['longitude','latitude']].to_numpy()
        b=m[['longitude_final','latitude_final']].to_numpy()
        for name in ['glob','g12']:
            for depth,p in [(15,0),(15,1.2),(15,3),(0,0),(0,1.2),(0,3)]:
                for rev in (0,1):
                    x0,x1,d0,d1=(b,a,t1,t0) if rev else (a,b,t0,t1)
                    z=track(x0,d0,d1,name,depth,p)
                    q.append(pd.DataFrame(dict(id=m.ID,state=m.state,t0=d0,t1=d1,
                              model=name,depth=depth,add_pct=p,
                              start_lon=x0[:,0],start_lat=x0[:,1],end_lon=x1[:,0],end_lat=x1[:,1],
                              pred_lon=z[:,0],pred_lat=z[:,1],error_km=distance(x1,z),
                              static_km=distance(x0,x1),from_example_km=distance(x0,on_arc(29.7)))))
    a=pd.concat(q,ignore_index=True)
    a.to_csv(R/'drifters.csv',index=False,float_format='%.5f')
    g=a[a.state.isin(['off','on'])].groupby(['t0','t1','state','model','depth','add_pct'])
    s=g.agg(total=('id','size'),finite=('error_km','count'),median_km=('error_km','median'),
            rest_km=('static_km','median'),near_km=('from_example_km','min')).reset_index()
    s.to_csv(R/'drifter_groups.csv',index=False,float_format='%.5f')
    print(s[(s.state=='on')&(s.depth==15)&(s.add_pct==0)].round(2).to_string(index=False))
    return s


def check_engine():
    """Independent integration using SciPy's adaptive DOP853 with WGS84 radii."""
    out=[]
    for name in ('glob','g12'):
        for dep,pct,angle in [(15,1.2,0),(0,2.,-20.)]:
            for begin,end,pos in [(T0,21.33,on_arc(29.7)),(21.33,T0,[97.775,-28.392778])]:
                def fn(g):
                    t,x,y,v=g.buffers
                    return RegularGridInterpolator((t,y,x),v)
                water=fn(grid(name,dep))
                air=fn(grid('wind'))
                c=np.exp(1j*np.deg2rad(angle))*pct/100
                def f(t,q):
                    x,y=q
                    u,v=air([[t,y,x]])[0]
                    w=(u+1j*v)*c
                    east,north=water([[t,y,x]])[0]+[w.real,w.imag]
                    a,b=6378137.,6356752.314245
                    r=np.deg2rad(y)
                    den=np.hypot(a*np.cos(r),b*np.sin(r))
                    return 86400*np.rad2deg([east*den/(a*a*np.cos(r)),north*den**3/(a*b)**2])
                sol=solve_ivp(f,[begin,end],pos,method='DOP853',max_step=.125,rtol=1e-10,atol=1e-11)
                assert sol.success
                ref=sol.y[:,-1]
                for h in (3.,1.,.25):
                    ours=track(pos,begin,end,name,dep,pct,angle,hours=h)
                    back=track(ours,end,begin,name,dep,pct,angle,hours=h)
                    out.append(dict(model=name,depth=dep,pct=pct,angle=angle,t0=begin,t1=end,h=h,
                                    adaptive_m=1000*distance(ours,ref),roundtrip_m=1000*distance(pos,back)))
    q=pd.DataFrame(out)
    q.to_csv(R/'solver.csv',index=False,float_format='%.6f')
    print(q.groupby('h')[['adaptive_m','roundtrip_m']].max())


if __name__=='__main__':
    print('GDP SHA-256',sha(buoys()))
    evaluate()
    check_engine()

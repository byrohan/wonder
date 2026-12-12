"""Cross-check the native trajectory loop with a separate SciPy interpolator."""
from datetime import date
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from passage import PARAM,origins,simulate,fields,YEARS,FIRST
from transport import integrate,distance,Velocity,START
from geo import write_csv

def scipy_model(first,case,days,slip=0j):
    z,frac,extra,angle=PARAM[case]
    current,wind,y=fields(z)
    start=(first-FIRST).days
    end=start+days+2
    clean=current[start-1:end]
    uv=np.where(clean==32767,np.nan,clean*.001)
    ocean=RegularGridInterpolator(((np.arange(-1,days+2)+.5)*24,
                           np.arange(-53.875,-2,.25),np.arange(40.125,116,.25)),uv)
    air=RegularGridInterpolator((np.arange(0,days+2,.25)*24,
                           y,np.arange(15.,130.,1.875)),wind[start*4:end*4])
    def velocity(p,h):
        t=np.column_stack((np.full(len(p),h),p[:,::-1]))
        v=ocean(t)
        if frac or extra or slip:
            flow=air(t)
            # Complex rotation, positive angle counterclockwise from downwind.
            w=flow[:,0]+1j*flow[:,1]
            q=(np.exp(1j*np.radians(angle))*(frac+extra/np.maximum(1e-6,abs(w)))+slip)*w
            v+=np.column_stack((q.real,q.imag))
        return v
    return velocity

def audit():
    x=origins(4)
    rows=[]
    for year in YEARS:
        first=date(year,3,8)
        for mode in ['current0','current15','left20','left10z0']:
            z=simulate(x,first,mode,duration=15,walk=0)
            assert np.all(z[:,3]==0)
            others={'scipy':scipy_model(first,mode,15)}
            if year==2014 and mode.startswith('current'):
                others['time_store']=Velocity('globcurrent','deep' if mode=='current15' else 'passive')
            for key,v in others.items():
                q=integrate(v,x,START,360+START,hours=6)
                delta=1000*distance(z[:,:2],q)
                rows.append(dict(year=year,case=mode,check=key,n=len(x),
                    median_m=round(float(np.median(delta)),8),worst_m=round(float(delta.max()),8)))
                assert delta.max()<.2
    write_csv('passage_checks.csv',rows)
    print('largest 15-day discrepancy (m)',max(r['worst_m'] for r in rows))

if __name__=='__main__':
    audit()

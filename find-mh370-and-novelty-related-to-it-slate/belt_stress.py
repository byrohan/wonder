"""Post-selection stress test for the initial 80% band, using new simulations."""
from focus import *

NTEST=2048
NEW=871047


def belt():
    rows=[]
    for mode in ('original','between'):
        south=np.arange(12 if mode=='original' else 11)*.025+31.175+(0 if mode=='original' else .0125)
        offsets=np.arange(-20,21,10) if mode=='original' else np.arange(-15,16,10)
        r=np.repeat(south,len(offsets))
        d=np.tile(offsets,len(south))
        az=WGS.inv(*on_arc(r-.001).T,*on_arc(r+.001).T)[0]
        x,y,_=WGS.fwd(*on_arc(r).T,az+90,d*1852)
        rows.append(pd.DataFrame(dict(site=mode,south=r,offset_nm=d,lon=x,lat=y)))
    return pd.concat(rows,ignore_index=True)


if __name__=='__main__':
    setup()
    t=belt()
    start=time.monotonic()
    a=[]
    for k in keys():
        out=assess(t,k,draw_for(k,NTEST,NEW),{})
        assert out.missing.sum()==0
        a.append(out)
        print(k,out.stable.min(),out.h06.min(),out.anytime.min(),round(time.monotonic()-start,1),flush=True)
    pd.concat(a).to_csv(R/'belt_stress.csv',index=False,float_format='%.7f')

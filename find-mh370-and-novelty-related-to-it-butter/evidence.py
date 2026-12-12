"""Joint check of trajectories, dated isotope temperatures, DTW score table and Fig S4."""
import csv
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter1d,minimum_filter1d
from pyproj import Geod
from lepas import pack,isotope,tab
from s4 import traces
from warp import dtw,reference
R=Path('results')
R.mkdir(exist_ok=True)
REUNION=(55.65,-20.94) # approximate NE shore point for a common distance, no beaching model
G=Geod(ellps='WGS84')
def export(file,rows):
    with (R/(file+'.csv')).open('w') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def dist(a):
    x,y=a[...,0].astype(float),a[...,1].astype(float)
    return G.inv(x,y,np.full_like(x,REUNION[0]),np.full_like(y,REUNION[1]))[2]/1e3

def bound(l,h,y,r):
    # Any monotone DTW path has to visit every i at least once.
    # Drop order and repetition constraints, and use continuous temperature intervals.
    mx=maximum_filter1d(y,2*r+1,mode='nearest')[:len(l)]
    mn=minimum_filter1d(y,2*r+1,mode='nearest')[:len(l)]
    return np.sqrt(np.nansum((np.maximum(0,l-mx)+np.maximum(0,mn-h))**2))

def interpolated():
    src,daily=isotope()
    i=np.array(src['days2-25'],int)
    assert np.array_equal(i,(np.array(src.date,dtype='datetime64[D]')-np.datetime64('2015-02-25')).astype(int))
    y=np.array(daily.temp)
    assert np.array_equal(daily['days2-25'],np.arange(155))
    h=np.interp(np.arange(155),i,src.temp)
    delta=abs(h-y)
    print('temperature inputs',len(i),'max difference',delta.max(),'over 0.01',np.sum(delta>.0100001))
    export('isotope_comparison',[dict(day=int(k),date=daily.date[k],knot=int(k in i),archived=float(y[k]),linear=round(h[k],6),absdiff=round(delta[k],6)) for k in np.where(delta>.0100001)[0]])
    return y,h

def check():
    y,h=interpolated()
    data=pack('Feb25')
    s=tab('Feb25')
    x=data[:,:,2].astype('f8')
    w=dtw(x[:,::2],y,3)
    v=dtw(x[:,::2],h,3)
    top=s.argsort()[:5]
    f=traces()
    assert set(top+1)==set(f)
    print('best vs linear',1+np.argsort(w)[:5],1+np.argsort(v)[:5])
    out=[]
    for i in top:
        p=data[i]
        t=x[i]
        z=f[i+1]
        rows=t[::2]
        tri=np.stack([t[:-1:2],t[1::2],t[2::2]])
        lo,hi=tri.min(0),tri.max(0)
        d=dist(p)
        assert abs(reference(rows,y)-w[i])<1e-8
        row=dict(id=i+1,score=s[i],daily=round(w[i],5),daily_rank=int((w<w[i]).sum()+1),
                 daily_linear=round(v[i],5),relaxed3=round(bound(lo,hi,y,3),5),
                 relaxed7=round(bound(lo,hi,y,7),5),s4_points=int(np.isfinite(z).sum()),
                 s4_vs_daily_rms=round(np.sqrt(np.nanmean((z-rows)**2)),4),
                 s4_bound=round(bound(z-.1,z+.1,y,3),4),
                 max_E=round(float(p[:,0].max()),3),max_km=round(d.max(),1),
                 end_km=round(d[-1],1),min_km=round(d.min(),1))
        print(row)
        out.append(row)
    export('reported_five',out)
    # Falsify simple axis, rounding and local daily aggregation explanations.
    sens=[]
    for shift_x,shift_y in [(0,0),(-5,-5),(-5,5),(5,-5),(5,5)]:
        for i,z in traces(shift_x,shift_y).items():
            t=x[i-1]
            variants=dict(midnight=t[::2],noon=t[1::2],mean=(t[:-1:2]+t[1::2])/2)
            for mode,m in variants.items():
                mask=np.isfinite(z[:len(m)])
                rms=np.sqrt(np.mean((z[:len(m)][mask]-m[mask])**2))
                sens.append(dict(id=i,dx=shift_x,dy=shift_y,mode=mode,count=int(mask.sum()),rms=round(rms,5),
                                 curve_bound=round(bound(z-.1,z+.1,y,3),5)))
    export('s4_sensitivity',sens)
    print('sensitivity min/max RMS',min(r['rms'] for r in sens),max(r['rms'] for r in sens))
    print('curve bound min',min(r['curve_bound']for r in sens))
    for test in [w,v]:
        ok=np.isfinite(test+s)
        print('finite',np.isfinite(test).sum(),'corr',np.corrcoef(s[ok],test[ok])[0,1], 'minimum',test.min())
if __name__=='__main__':check()

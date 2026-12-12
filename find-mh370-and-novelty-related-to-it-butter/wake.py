"""Local versus spatial changes along a recovered simulation in the shell study."""
from hydrography import *
from atmos import clip
from forcing import F,X,Y
from scipy.interpolate import RegularGridInterpolator
from functools import lru_cache
@lru_cache(maxsize=2)
def ocean(year):
    clip('sst',year)
    with np.load(F/f'sst{year}.npz') as f:
        t=(f['t']-np.datetime64(str(year)+'-02-25T00'))/np.timedelta64(1,'D')
        return RegularGridInterpolator((t,Y,X),f['v'],bounds_error=False)
def parts(o,d,x,y):
    # Average both exact decompositions for each day. A temporal difference is
    # Eulerian local change, including advection of different water through a point.
    x,y,d=np.broadcast_arrays(x,y,d)
    u=o((d,y,x))
    old=o((d[...,1:],y[...,:-1],x[...,:-1]))
    new=o((d[...,:-1],y[...,1:],x[...,1:]))
    du=np.diff(u,axis=-1)
    local=(du+old-new)/2
    motion=(du-old+new)/2
    assert np.allclose(du,local+motion,equal_nan=True)
    return u,local,motion
def test():
    p=pd.read_csv('results/movie_positions.csv')
    a=p.query('colour=="red" and day<=15').copy()
    d,x,y=[a[c].to_numpy() for c in ('day','lon','lat')]
    assert np.array_equal(d,np.arange(16))
    g=cyclone()
    g=g[g.day.between(0,15)].copy()
    g['km']=closest(g.LON,g.LAT,np.interp(g.day,d,x),np.interp(g.day,d,y))
    print(g.nsmallest(2,'km'))
    export('glenda',g.round(3).to_dict('records'))
    rows=[]
    for year in range(2012,2018):
        o=ocean(year)
        u,l,m=parts(o,d,x,y)
        print(year,np.round([u[3]-u[2],l[2],m[2],u[15]-u[0],l.sum(),m.sum()],3))
        for i in range(1,16):
            rows.append(dict(year=year,day=i,temperature=round(u[i],5),change=round(u[i]-u[i-1],5),
                             local=round(l[i-1],5),motion=round(m[i-1],5)))
    export('wake_changes',rows)
    o=ocean(2015)
    u,l,m=parts(o,d,x,y)
    assert np.max(np.abs(u-a.oisst_C))<.001
    ctrl=[]
    for label,vals in [('east_deg',np.arange(-14,15)),('east_quarter',np.arange(-56,57)*.25),
                        ('day',np.arange(-30,31)),('latitude',np.arange(-5,6)),('position',np.arange(-2,3)*.084)]:
        dx=vals if label.startswith('east') or label=='position' else vals*0
        dy=vals if label.startswith('lat') or label=='position' else vals*0
        dt=vals if label=='day' else vals*0
        w,r,v=parts(o,d+dt[:,None],x+dx[:,None],y+dy[:,None])
        ok=np.isfinite(r[:,2])
        print(label,len(vals),ok.sum(),'as cold or colder (incl 0)',(r[:,2]<=l[2]+1e-9).sum(),
              '15d', (w[:,-1]-w[:,0]<=u[-1]-u[0]+1e-9).sum(),np.round(r[:,2].min(),3))
        for k,value in enumerate(vals):
            ctrl.append(dict(test=label,offset=value,local_day3=round(r[k,2],5),motion_day3=round(v[k,2],5),
                             delta15=round(w[k,-1]-w[k,0],5),local15=round(r[k].sum(),5),motion15=round(v[k].sum(),5)))
    export('wake_controls',ctrl)
    return a,g
if __name__=='__main__':test()

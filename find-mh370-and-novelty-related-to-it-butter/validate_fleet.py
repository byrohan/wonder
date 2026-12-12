"""Numerical checks independent of the C++ interpolation and grid cache."""
from fleet import *
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates
def check():
    params=MODELS['nominal']
    data=read(2014,15)
    currents,wind,xw,yw,sst=data
    f,s,scale=field(data,params)
    g=np.random.default_rng(96565)
    n=2500
    ix=g.integers(0,len(X),n)
    iy=g.integers(0,len(Y),n)
    it=g.integers(0,2032,n)
    times=(it+.5)/4
    cw=RegularGridInterpolator((np.arange(2033)*.25,yw,xw),wind)
    u,v=cw((times,Y[iy],X[ix])).T
    # Exact spatial nodes, only interpolate in time for currents.
    a=times+1.5
    j=a.astype(int)
    z=currents[j,iy,ix]*(1-(a-j))[:,None]+currents[j+1,iy,ix]*(a-j)[:,None]
    bearing=np.arctan2(v,u)+np.pi/12
    speed=.012*np.hypot(u,v)+.1
    z+=np.c_[np.cos(bearing),np.sin(bearing)]*speed[:,None]
    # Verify metric scale with differential WGS84 inverse distances.
    def percell(dx,dy):
        return G.inv(X[ix],Y[iy],X[ix]+dx,Y[iy]+dy)[2]*.25/1e-5
    field_speed=f[it,iy,ix]*np.c_[percell(1e-5,0),percell(0,1e-5)]/21600
    assert np.array_equal(np.isfinite(field_speed),np.isfinite(z))
    maxspeed=np.nanmax(abs(field_speed-z))
    print('grid max velocity difference m/s',maxspeed)
    assert maxspeed<.00001
    # Deterministic trajectories compared at every day using scipy's interpolator.
    x,b,cr=origins(12,86754)
    out,T,cps=runbatch((f,s,scale),x,98,0.,2,True)
    current=(x-[X[0],Y[0]])*4
    rows=[]
    for i,grid in enumerate(f):
        def sample(r):
            return np.stack([map_coordinates(grid[...,k],r[:,::-1].T,order=1,output=np.float64,cval=np.nan)for k in (0,1)],axis=1)
        pred=current+.5*sample(current)
        current=current+sample(pred)
        if (i+1)%4==0:
            day=(i+1)//4
            if day not in (1,7,15,30,90,180,365,508):continue
            ref=current*.25+[X[0],Y[0]]
            c=cps[:,day].astype(float)
            v=G.inv(*ref.T,*c.T)[2]
            rec=dict(day=day,common=int(np.isfinite(v).sum()),median_m=round(np.nanmedian(v),4),
                     maximum_m=round(np.nanmax(v),4),over_1km=int(np.sum(v>1e3)),p90_m=round(np.nanpercentile(v,90),4),mask_difference=int(np.sum(np.isfinite(c[:,0])!=np.isfinite(ref[:,0]))))
            rows.append(rec)
            print(rec)
    export('integrator',rows)
    # Validate temp series at all daily positions for complete tracks.
    sel=np.where(out[:,0]==0)[0]
    pt=cps[sel,315:]
    t=RegularGridInterpolator((np.arange(194),Y,X),sst,bounds_error=False)((np.arange(194)[None,:],pt[:,:,1],pt[:,:,0]))
    e=np.abs(t-T[sel])
    print('temperature max',np.nanmax(e),'mask difference',np.sum(np.isfinite(t)!=np.isfinite(T[sel])))
    assert np.nanmax(e)<.001
    # Constant fields and artificial grid crossing, with exact daily substeps.
    for direction in [-1,1]:
        small=np.zeros((1,176,288,2),'f4')
        small[...,0]=direction/128
        small[...,1]=1/256
        const=np.broadcast_to(small,(508,176,288,2)).copy()
        launch=np.array([[67.,-37.],[40.25,-10.],[111.75,-28.]])
        out,T,cp=runbatch((const,s,scale),launch,44,0,0,True)
        assert out[0,0]==0 and out[1 if direction<0 else 2,0]==1
        assert np.max(abs(cp[0,-1]-launch[0]-np.array([direction/128,1/256])*.25*508))<1e-6
        del const
    print('all field checks passed')
if __name__=='__main__':check()

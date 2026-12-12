"""Cross-model transport planning and checks on regional buoy motion."""
from .transport import *
from .worldview import *
import ctypes as ct,subprocess
from hashlib import sha256
@lru_cache
def build():
    path=D/'march.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','search/ocean_step.cpp','-o',str(path)],check=True)
    f=ct.CDLL(str(path.resolve())).march
    f.argtypes=[ct.c_void_p]*4+[ct.c_int,ct.c_double,ct.c_double,ct.c_int,ct.c_double,ct.c_double,ct.c_void_p]
    f.restype=None
    return f
@lru_cache(2)
def g12(level):
    with np.load(D/'g12.npz')as d:
        assert d['date'][0]==np.datetime64('2014-03-07') and d['date'][-1]==np.datetime64('2014-04-02')
        x=d['lon'];y=d['lat']
        data=d['data'][int(level==15)]
    return np.where(data==-32767,np.nan,data*.0006103701889514923).astype('f4'),x,y
def param(k,axis):
    a=np.asarray(axis,dtype=float)
    assert np.max(np.abs(a-np.linspace(a[0],a[-1],len(a))))<2e-5
    return [a[0],(len(a)-1)/(a[-1]-a[0]),len(a)]
def integrate(x,y,start,end,name,model='glob',step=3,cen=.5,year=2014):
    depth,f,theta=CONFIG[name] if isinstance(name,str) else name
    if model=='glob':c,s,t,base=vel(depth,year),X,Y,-2.
    else:
        assert model=='g12' and year==2014
        c,s,t=g12(depth);base=-1.
    w=air(year)
    return invoke(x,y,start,end,c,w,s,t,X,Y,base+cen,step,f,theta)
def invoke(x,y,start,end,c,w,s,t,q,r,offset,step,frac,theta):
    a,b=frac*np.cos(np.deg2rad(theta)),frac*np.sin(np.deg2rad(theta))
    dims=np.array([*param('x',s),*param('y',t),offset,1.,len(c),*param('x',q),*param('y',r),0.,4.,len(w)],np.float64)
    assert c.shape[1:]==(len(t),len(s),2) and w.shape[1:]==(len(r),len(q),2)
    for array in [c,w]:
        assert array.flags.c_contiguous and array.dtype==np.float32
    u=np.ascontiguousarray(np.column_stack((x,y)),dtype='f8')
    assert u.ndim==2 and u.shape[1]==2
    v=np.empty_like(u)
    steps=max(1,math.ceil(abs(end-start)*24/step))
    build()(c.ctypes.data,w.ctypes.data,dims.ctypes.data,u.ctypes.data,len(u),start,end,steps,a,b,v.ctypes.data)
    return v[:,0],v[:,1]
def errors(x,y,u,v):
    az,_,r=GEOD.inv(x,y,u,v)
    return np.column_stack((r*np.sin(np.deg2rad(az)),r*np.cos(np.deg2rad(az))))*.001
def check():
    x=np.array([82.,89.,96.,98.,101.]);y=np.array([-31.,-25.,-28.,-29.,-23.])
    a=integrate(x,y,WV1,WV2,'wind2')
    b=advect(x,y,field('wind2',WV1,WV2))
    err=GEOD.inv(*a,*b)[2]
    print('separate Python agreement m',err,flush=True)
    # The legacy Python routine interpolates *angular* displacements, giving
    # small differences. Duplicate C++ order of operations independently.
    from scipy.interpolate import RegularGridInterpolator as RGI
    c=RGI((np.arange(35)-1.5,Y,X),vel(15))
    w=RGI((np.arange(121)/4,Y,X),air())
    r=x.copy();q=y.copy()
    n=math.ceil((WV2-WV1)*8);d=(WV2-WV1)/n
    def rate(day,lon,lat):
        p=np.c_[np.full(len(lon),day),lat,lon]
        u,v=(c(p)+w(p)*.02).T
        a=1-GEOD.es*np.sin(np.radians(lat))**2
        b=86400*d*np.sqrt(a)*180/(GEOD.a*np.pi)
        return u*b/np.cos(np.radians(lat)),v*b*a/(1-GEOD.es)
    for t in WV1+(np.arange(n)+.5)*d:
        i,j=rate(t,r,q)
        i,j=rate(t,r+i*.5,q+j*.5);r+=i;q+=j
    assert max(err)<20.
    check_error=GEOD.inv(*a,r,q)[2]
    print('physical velocity interpolation agreement m',check_error)
    assert np.max(check_error)<.001
    assert np.max(GEOD.inv(*integrate(*a,WV2,WV1,'wind2'),x,y)[2])<10.
    for sign in [-1,1]:
        z=np.zeros((120,6,6,2),np.float32);z[...,1]=1.
        axes=np.arange(-5.,1.)
        xx,yy=invoke(np.array([-3.]),np.array([-3.]),10.,10.+sign,z,z*0,axes,axes,axes,axes,0.,1,0.,0.)
        assert abs(GEOD.inv(-3.,-3.,xx[0],yy[0])[2]-86400)<.02
    print('constant speed checks passed')
if __name__=='__main__':check()

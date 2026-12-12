"""Simulate common survey-line phases and debris layouts. No modelling of echoes."""
from .terrain_grid import gc,dem,pix,D,R,geo
from .benchmark import Q,contacts
import numpy as np,pandas as pd,ctypes as ct,subprocess,sys,time,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from scipy.stats import qmc
from grid import GEOD
METRICS='nominal low high envelope slant short smooth_slant cross both'.split()
K=32
def build(libname='fields.so'):
    lib=D/libname
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','search/fields.cpp','-o',str(lib)],check=True)
    f=ct.CDLL(str(lib.resolve())).trials
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_double,ct.c_void_p,ct.c_int,ct.c_int,ct.c_double,ct.c_void_p]
    f.restype=None
    return f
def cases():
    df=pd.read_csv(R/'seeds.csv')
    for e in df.itertuples():yield e.key,e.lon,e.lat
    for p in ['results/visibility/visibility.geojson','results/MH370-records.geojson']:
        for ft in json.load(open(p))['features']:
            a=ft['properties']
            if a.get('id','').startswith('L'):
                for t in range(1,10):
                    az,_,s=GEOD.inv(a['from_lon'],a['from_lat'],a['to_lon'],a['to_lat'])
                    lon,lat,_=GEOD.fwd(a['from_lon'],a['from_lat'],az,s*t/10.)
                    yield a['id']+'-'+str(t),lon,lat
            elif 'code' in a:yield a['code'],a['reference_lon'],a['reference_lat']
            else:yield a['id'],a['lon'],a['lat']
    for c in contacts():
        key=c['CONTACT_RE'].split('_')[0]
        if key in Q:yield key,*c['lonlat']
def layouts(name='box',m=12,rep=0,k=K):
    # Same Sobol sweep at different sites, independent scramble by replication.
    u=qmc.Sobol(d=7+k*2,scramble=True,seed=7324+rep).random_base2(m)
    out=np.empty((len(u),5+k*3),np.float64)
    shift=100;length=width=200;h=1.;spacing=1700.
    if name=='wide':length,width=600,200
    elif name=='low_debris':length,width,h=300,250,.25
    elif name=='tall':h=5.
    elif name=='tight':length=width=80
    elif name=='dense':spacing=1600
    elif name=='sparse':spacing=1800
    elif name=='move':shift=350
    elif name=='mix':length,width=600,200
    elif name=='box' or name=='interleave':pass
    else:raise ValueError(name)
    out[:,0]=np.deg2rad(u[:,0]*30-15)
    out[:,1]=spacing;out[:,2]=u[:,1]*spacing;out[:,3]=u[:,2]*spacing
    out[:,4]=np.pi/2
    if name=='interleave':out[:,3]=out[:,2]+spacing/2;out[:,4]=0
    rad=np.sqrt(u[:,3,None])*shift
    theta=u[:,4,None]*np.pi*2
    rot=u[:,5,None]*np.pi
    a,b=(u[:,7::2]-.5)*length,(u[:,8::2]-.5)*width
    out[:,5::3]=a*np.cos(rot)-b*np.sin(rot)+rad*np.cos(theta)
    out[:,6::3]=a*np.sin(rot)+b*np.cos(rot)+rad*np.sin(theta)
    out[:,7::3]=h
    if name=='low_debris':out[:,7:16:3]=1.
    if name=='mix':
        out[:,7::3]=.25
        out[:,7:16:3]=5.
    return out
def simulate(fn,bed,i,j,dx,dy,fields,step=5.):
    # All tests use a cropped DEM with generous protection at the boundaries.
    assert bed.flags.c_contiguous and bed.dtype==np.float32
    assert 35<i<bed.shape[0]-35 and 35<j<bed.shape[1]-35 and min(dx,dy)>100
    assert fields.flags.c_contiguous and fields.dtype==np.float64
    assert np.isfinite(fields).all() and np.max(np.abs(fields[:,5:]))<1100
    k=(fields.shape[1]-5)//3
    assert 1<=k<=64 and k*3+5==fields.shape[1] and np.all(fields[:,1]>1000) and step>=.1
    out=np.empty((len(fields),10),np.int8)
    fn(bed.ctypes.data+4*(i*bed.shape[1]+j),bed.shape[1],dx,dy,fields.ctypes.data,len(out),k,step,out.ctypes.data)
    return out
def runone(fn,z,rows,case,base,step=5):
    key,lon,lat=case
    y,x=pix(lon,lat);i,j=round(y),round(x)
    dy,dx=rows[i,2],rows[i,1]
    f=base.copy();f[:,0]+=rows[i,3]
    f[:,5::3]+=(x-j)*dx;f[:,6::3]+=(y-i)*dy
    v=simulate(fn,z,i,j,dx,dy,f,step)
    a=v[v[:,9]==1,:9]
    if len(a):
        assert (a>=0).all() and (a<=K).all()
        for l,r in [(2,0),(3,0),(0,1),(0,4),(0,5),(3,6),(8,0),(8,7)]:assert (a[:,l]<=a[:,r]).all()
    return v
def stats(key,name,arr):
    # summary over scrambles and standard error for extreme counts only
    out=[]
    for a,metric in enumerate(METRICS):
        z=np.where(arr[:,:,9]==1,arr[:,:,a].astype(float),np.nan);keep=np.isfinite(z)
        n=keep.sum()
        if not n:continue
        allmiss=z==K;most=z>=26
        with np.errstate(invalid='ignore'):
            byrep=allmiss.sum(axis=1)/keep.sum(axis=1)
        out.append(dict(key=key,layout=name,variant=metric,total=z.size,valid=n,
             blocked_pct=100*np.nanmean(z)/K,most_pct=100*most.sum()/n,all_pct=100*allmiss.sum()/n,
             all_n=allmiss.sum(),se_pp=100*np.nanstd(byrep,ddof=1)/np.sqrt(len(byrep)) if len(z)>1 else np.nan))
    return out
def main(names,m=11,reps=4,nthreads=4):
    inputs=list(cases());fn=build();z=dem();rows=gc()
    assert len(set(d[0]for d in inputs))==len(inputs)
    print(len(inputs),'sites',reps,'replicates of',2**m,'layouts per scenario',flush=True)
    t=time.time()
    for name in names:
        data=np.array([layouts(name,m,r)for r in range(reps)])
        def worker(c):return np.array([runone(fn,z,rows,c,b)for b in data])
        result=[]
        with ThreadPoolExecutor(max_workers=nthreads) as pool:
            for j,(c,a) in enumerate(zip(inputs,pool.map(worker,inputs))):
                result+=stats(c[0],name,a)
                if (j+1)%25==0:print(name,j+1,'time',round(time.time()-t,2),flush=True)
        df=pd.DataFrame(result)
        df.to_csv(R/('fields_'+name+'.csv'),index=False,float_format='%.6f')
        print(name,df[df.variant=='nominal'].nlargest(6,'all_pct').round(3).to_string(index=False),flush=True)
        print('CPU',round(time.process_time(),1),'elapsed',round(time.time()-t,1),flush=True)
if __name__=='__main__':
    main(sys.argv[1:]or ['box','wide','tall','low_debris','dense','sparse','move','tight','mix','interleave'])

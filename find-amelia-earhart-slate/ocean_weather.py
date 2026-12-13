"""Weather covariates for a blocked modern buoy hindcast."""
import hashlib
from pathlib import Path
import subprocess
import netCDF4 as nc
import numpy as np
from scipy.ndimage import map_coordinates
from sample import Archive,CENTERS
from sea import H,ROT
from summer import series

ROOT=Path('sources')
SOURCE='https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc'
START=np.datetime64('1937-07-02T20:13:00').astype('int64')
LOC={'A':(85,-15),'gap':(88,-12),'east':(14,22),'near':(5,15),'S':(-48,-20),'B':(75,-25)}
HORIZONS=np.array([24,48,168,384])
BLOCKS=[(-720,-168),(-168,0),(0,24),(24,48),(48,168),(168,384)]


def ocean():
    path=ROOT/'sst.nc'
    if not path.exists():
        temp=path.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','--max-filesize','210000000',
                        '-fsSL','--retry','2','--retry-delay','15','--max-time','360','-o',str(temp),SOURCE],check=True)
        temp.replace(path)
    with nc.Dataset(path) as d:
        t=d['time']
        n=(2016-1854)*12
        months=nc.num2date(t[:n],t.units)
        assert all((v.year-1854)*12+v.month-1==j for j,v in enumerate(months))
        assert np.array_equal(d['lat'][38:50],np.arange(12,-12,-2))
        assert np.array_equal(d['lon'][76:112],np.arange(152,224,2))
        q=d['sst'][(1936-1854)*12:n,38:50,76:112]
        assert d['sst'].units=='degC'
        z=q.filled(np.nan).astype(float)
    sha=hashlib.sha256(np.nan_to_num(z,nan=-999.).astype('<f8').tobytes()).hexdigest()
    print('SST study subset SHA256',sha,flush=True)
    if Path('sst.sha256').exists():assert sha==Path('sst.sha256').read_text().split()[0]
    return z


def openwater(z,step=24):
    ix=z.select([-120.,0.],1000)
    u=H+z.xyz[ix]/60
    ok=(u[:,1]>=-4)&(u[:,1]<=6)&(u[:,0]>=172)&(u[:,0]<=190)&(z.year[ix]<=2015)&(z.year[ix]>=1979)
    return ix[ok&(z.t[ix]%(3600*step)==0)]


def climate(sst,when,xy,year):
    # Sample winds at the fixed origin rather than positions known only
    # after observing the drifter. Three-hour midpoints, end-exclusive.
    start,lat,lon,temp=series(year)
    first=(when-start.astype('datetime64[s]').astype('int64'))/10800
    x,y=(H+xy/60).T
    wx,wy=(x-lon[0])/2,(y-lat[0])/2
    hrs=(np.arange(-720,384,3)+1.5)
    coord=np.array(np.broadcast_arrays(first[:,None]+hrs/3,wy[:,None],wx[:,None]))
    w=np.stack([map_coordinates(v,coord,order=1,cval=np.nan) for v in np.moveaxis(temp,-1,0)],2)
    assert np.isfinite(w).all()
    feat=[w[:,(hrs>a)&(hrs<b)].mean(1) for a,b in BLOCKS]
    # Monthly SST at origin, across-latitude and across-longitude contrasts
    # at plus/minus 2 degrees, and prior month. Never use an endpoint.
    mi=when.astype('datetime64[s]').astype('datetime64[M]').astype(int)+(1970-1936)*12
    u,v=(x-152)/2,(12-y)/2
    def at(lag,du=0,dv=0):
        return map_coordinates(sst,[mi-lag,v+dv,u+du],order=1,cval=np.nan)
    other=np.c_[at(1),at(0),at(0,1)-at(0,-1),at(0,0,-1)-at(0,0,1)]
    assert np.isfinite(other).all()
    return np.column_stack(feat+[other])


def build(step=24):
    z=Archive()
    ix=openwater(z,step)
    sst=ocean()
    out=np.full((len(ix),16),np.nan)
    ys=z.year[ix]
    for yr in np.unique(ys):
        j=ys==yr
        out[j]=climate(sst,z.t[ix[j]],z.xyz[ix[j]],int(yr))
        print('year',yr,'starts',j.sum(),flush=True)
    target=np.array(list(LOC.values()))@ROT
    cf=climate(sst,np.full(len(target),START),target,1937)
    print('1937 at gap:',cf[1].round(3))
    paths=z.paths(ix)
    obs=paths[:,HORIZONS//6]/HORIZONS[:,None]
    print('rows',len(ix),'IDs',len(np.unique(z.ids[ix])),'years',len(np.unique(ys)))
    np.savez_compressed(ROOT/f'analog{step}.npz',idx=ix,xyz=z.xyz[ix],ids=z.ids[ix],years=ys,
                        clock=z.t[ix],features=out,truth=obs,target=target,conditions=cf)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--step',type=int,default=24,choices=[6,24])
    build(p.parse_args().step)

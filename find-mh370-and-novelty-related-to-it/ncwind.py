"""Six-hourly NCEP/DOE Reanalysis 2 Gaussian-grid 10 m vector winds."""
from sources import DATA,retrieve,digest
from netCDF4 import Dataset,num2date
import numpy as np
from datetime import datetime,timedelta

BASE="https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2/gaussian_grid/"
ROOT=DATA/'r2wind'

def annual(yr):
    uv=[]
    for component in ['uwnd','vwnd']:
        file=f"{component}.10m.gauss.{yr}.nc"
        p=retrieve(BASE+file,"r2wind/"+file,size_limit=120_000_000)
        with Dataset(p) as ds:
            x,y=ds['lon'][:].data,ds['lat'][:].data
            t=ds['time']
            dt=num2date(t[:],t.units,only_use_cftime_datetimes=False)
            print(yr,component,dt[0],dt[-1],ds[component].dimensions,ds[component].units,flush=True)
            assert dt[0]==datetime(yr,1,1) and dt[-1]==datetime(yr,12,31,18)
            assert np.all(np.diff(t[:])==6)
            assert ds[component].units in ['m/s','m s-1','m/s ']
            ix=np.flatnonzero((x>=15)&(x<=130))
            iy=np.flatnonzero((y>=-60)&(y<=4))
            v=np.squeeze(ds[component][...,iy[0]:iy[-1]+1,ix[0]:ix[-1]+1]).filled(np.nan)
            assert np.all(np.isfinite(v)) and v.shape==(len(dt),len(iy),len(ix))
            uv.append(v)
    y,x=y[iy],x[ix]
    out=np.stack(uv,axis=-1).astype(np.float32)
    if y[0]>y[-1]:
        y,out=y[::-1],out[:,::-1]
    np.savez(ROOT/f'{yr}.npz',x=x,y=y,uv=out)

if __name__=='__main__':
    for yr in [2014,2015,2012,2013,2016,2017]:
        annual(yr)

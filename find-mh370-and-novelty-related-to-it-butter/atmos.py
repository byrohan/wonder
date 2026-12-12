"""NOAA PSL annual files, local extraction for the study region."""
from forcing import F,X,Y,PSL,np,time,requests,Dataset,num2date,sha256
from hashlib import file_digest
def clip(name,year):
    is_sst=name=='sst'
    suffix=f'noaa.oisst.v2.highres/sst.day.mean.{year}.nc' if is_sst else f'ncep.reanalysis2/gaussian_grid/{name}.10m.gauss.{year}.nc'
    raw=F/suffix.split('/')[-1]
    out=F/f'{name}{year}.npz'
    if out.exists():return
    if not raw.exists():
        for trial in range(4):
            try:
                with requests.get(PSL+suffix,stream=True,timeout=(20,120)) as r:
                    r.raise_for_status()
                    with raw.with_suffix('.part').open('wb') as g:
                        for chunk in r.iter_content(2**20):g.write(chunk)
                    raw.with_suffix('.part').replace(raw)
                break
            except requests.RequestException:
                if trial==3: raise
                time.sleep(10*(trial+1))
    with raw.open('rb') as g:h=file_digest(g,'sha256').hexdigest()
    with Dataset(raw) as d:
        x,y=d['lon'][:].data,d['lat'][:].data
        q=d['time']
        t=np.array([str(a) for a in num2date(q[:],q.units)],dtype='datetime64[h]')
        inc=24 if is_sst else 6
        assert np.array_equal(t,np.arange(f'{year}-01-01T00',f'{year+1}-01-01T00',np.timedelta64(inc,'h'),dtype='datetime64[h]'))
        x0,x1=(40,112) if is_sst else (35,117)
        y0,y1=(-50,-6) if is_sst else (-55,-2)
        i=np.where((x>=x0)&(x<=x1))[0]
        j=np.where((y>=y0)&(y<=y1))[0]
        v=np.squeeze(d[name][...,j.min():j.max()+1,i.min():i.max()+1]).astype('f4').filled(np.nan)
        x,y=x[i],y[j]
        if y[-1]<y[0]:y,v=y[::-1],v[:,::-1]
        if is_sst:assert np.array_equal(x,X) and np.array_equal(y,Y)
        else:assert np.isfinite(v).all()
        print(raw,h,d[name].units,v.shape,np.nanmin(v),np.nanmax(v),flush=True)
        np.savez(out,x=x,y=y,t=t,v=v,sha256=h)
    raw.unlink()
if __name__=='__main__':
    import sys
    for year in map(int,sys.argv[1:]):
        for name in ['sst','uwnd','vwnd']:clip(name,year)

"""Retrieve contemporaneous cyclone locations, in-situ profiles, surface drifters."""
from datetime import date, timedelta
from pathlib import Path
import time, requests, hashlib
import numpy as np,pandas as pd
from netCDF4 import Dataset,num2date,chartostring
from evidence import export,G
STOR=Path('cache')
ARGO='https://data-argo.ifremer.fr/geo/indian_ocean/2015/'
TRACK='https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.SI.list.v04r01.csv'
BUOY='https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.csv?ID,time,latitude,longitude,sst,err_sst,drogue_lost_date&time>=2015-02-10T00:00:00Z&time<=2015-03-25T18:00:00Z&latitude>=-35&latitude<=-18&longitude>=52&longitude<=82'
def fetch(name,url):
    p=STOR/name
    p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        for i in range(4):
            time.sleep(1.3 if i==0 else 4**i)
            try:
                with requests.get(url,stream=True,timeout=(20,100)) as r:
                    r.raise_for_status()
                    with p.with_suffix('.part').open('wb') as fp:
                        for b in r.iter_content(2**19):fp.write(b)
                p.with_suffix('.part').replace(p)
                break
            except requests.RequestException:
                if i==3:raise
    return p
def inputs():
    for i in range(38):
        day=date(2015,2,10)+timedelta(days=i)
        f=day.strftime('%m/%Y%m%d_prof.nc')
        yield fetch('argo/'+f,ARGO+f)
    yield fetch('si.csv',TRACK)
    yield fetch('region.csv',BUOY)
def getall():
    rows=[]
    for p in inputs():
        with p.open('rb') as fp:h=hashlib.file_digest(fp,'sha256').hexdigest()
        rows.append(dict(path=p.as_posix(),sha256=h))
        print(p,p.stat().st_size,flush=True)
    export('hydro_inputs',rows)
if __name__=='__main__':getall()

def closest(lon,lat,x=66.0394,y=-26.6967):
    lon,lat,x,y=np.broadcast_arrays(*(np.asarray(t,float) for t in (lon,lat,x,y)))
    return G.inv(lon,lat,x,y)[2]*.001

def selected():
    rows=[]
    for p in inputs():
        if p.suffix!='.nc':continue
        with Dataset(p) as f:
            lon=f['LONGITUDE'][:]
            lat=f['LATITUDE'][:]
            keep=(lat>=-35)&(lat<=-18)&(lon>=52)&(lon<=82)
            for k in ('POSITION_QC','JULD_QC'):keep&=(f[k][:]==b'1')
            keep&=np.isin(f['DATA_MODE'][:],[b'D',b'A']) & (f['DIRECTION'][:]==b'A')
            for i in np.flatnonzero(keep):
                z,t=[f[k+'_ADJUSTED'][i].filled(np.nan) for k in ['PRES','TEMP']]
                good=np.isfinite(z+t)
                for k in ['PRES','TEMP']:good&=(f[k+'_ADJUSTED_QC'][i].filled(b'9')==b'1')
                j=np.flatnonzero(good&(z>=0)&(z<=10))
                if not len(j):continue
                m=j[z[j].argmin()]
                stamp=num2date(f['JULD'][i],f['JULD'].units).strftime('%Y-%m-%dT%H:%M:%S')
                pos=round(float(lon[i]),5),round(float(lat[i]),5)
                rows.append(dict(time=stamp,WMO=b''.join(f['PLATFORM_NUMBER'][i].filled(b' ')).decode().strip(),
                                 cycle=int(f['CYCLE_NUMBER'][i]),mode=f['DATA_MODE'][i].item().decode(),lon=pos[0],lat=pos[1],
                                 dbar=round(float(z[m]),3),celsius=round(float(t[m]),4),km=round(float(closest(*pos)),2)))
    a=pd.DataFrame(rows).sort_values(['time','WMO']).drop_duplicates(['WMO','cycle'])
    export('argo_region',a.to_dict('records'))
    return a
def cyclone():
    a=pd.read_csv(fetch('si.csv',TRACK),skiprows=[1],usecols=['SID','ISO_TIME','LAT','LON','WMO_WIND','NAME'],low_memory=False)
    a=a[a.SID=='2015050S11094'].copy()
    a['day']=(pd.to_datetime(a.ISO_TIME)-pd.Timestamp('2015-02-25'))/pd.Timedelta(days=1)
    assert (a.NAME=='GLENDA').any()
    return a
def near():
    a=selected()
    print('Argo',len(a),a.WMO.nunique())
    print(a[a.time.str[:10].between('2015-02-25','2015-03-03')].nsmallest(8,'km').to_string(index=False))
    b=pd.read_csv(fetch('region.csv',BUOY),skiprows=[1])
    b['km']=closest(b.longitude,b.latitude)
    sub=b[b.time.str[:10].between('2015-02-27','2015-03-01')]
    r=sub.nsmallest(1,'km').iloc[0]
    print('GDP',b.ID.nunique(),r.to_dict())
    a['group']='Argo'
    mid=b[b.time.str[11:13]=='00'].rename(columns=dict(ID='WMO',longitude='lon',latitude='lat',sst='celsius')).copy()
    mid['group']='GDP'
    mid['time']=mid.time.str[:-1]
    markers=pd.read_csv('results/movie_positions.csv').query('colour=="red"').set_index('day')
    c=pd.concat([a,mid])
    c['day']=(pd.to_datetime(c.time)-pd.Timestamp('2015-02-25'))/pd.Timedelta(days=1)
    c=c[c.day.between(0,15)].copy()
    x,y=[np.interp(c.day,markers.index,markers[k]) for k in ['lon','lat']]
    c['sep']=closest(c.lon,c.lat,x,y)
    out=c.sort_values('sep').drop_duplicates('WMO')
    print('near movie',out[['time','group','WMO','sep','celsius']].head(5).to_string(index=False))
    export('hydro_nearest',out[['time','group','WMO','lon','lat','sep','celsius']].round(4).to_dict('records'))
if __name__=='__main__':near()

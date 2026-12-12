"""Matched 15-day real buoy tests on the same grids of starting points."""
from actual import *
from coral import URL as CRW
def inputs(year):
    for i in range(16):
        dt=date(year,2,25)+timedelta(days=i)
        name=dt.strftime('coraltemp_v3.1_%Y%m%d.nc')
        yield i,fetch('crw/'+name,CRW.replace('/2015/',f'/{year}/')+name)
def night(year,checks):
    data=[]
    for i,p in inputs(year):
        with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
        checks.append(dict(name=p.name,sha256=h))
        with Dataset(p) as a:
            dt=num2date(a['time'][:],a['time'].units)[0].strftime('%Y-%m-%d')
            assert dt==str(date(year,2,25)+timedelta(days=i))
            x=a['lon'][:].data;y=a['lat'][:].data
            xi,xj=x.searchsorted([41.,110.]);yi,yj=y.searchsorted([-48.,-8.])
            assert a['analysed_sst'].units=='degrees_Celsius'
            data.append(a['analysed_sst'][0,yi:yj,xi:xj].filled(np.nan))
        print(p,flush=True)
    return RegularGridInterpolator((np.arange(16),y[yi:yj],x[xi:xj]),np.stack(data),bounds_error=False)
def paired():
    from forcing import currents
    currents(15)
    checks=[];results=[]
    for year in [2015,2013,2014,2016,2017]:
        rows=truth(year)
        paths=gridpaths(year)
        for source,o in [('OISST',ocean(year)),('CRW',night(year,checks))]:
            for model in ['stationary','current']:
                results.extend(verify_year(year,model,source,o,paths,rows))
        print(year,len(rows),flush=True)
    export('crw_daily',checks)
    df=pd.DataFrame(results)
    export('realtest',results)
    v=df.groupby(['source','motion','features','number'],sort=True).agg(records=('ID','size'),instruments=('ID','nunique'),med_km=('km','median'),
        baseline_km=('base_km','median'),mean_km=('km','mean'),within_200=('km',lambda a:np.mean(a<=200)),any200=('any200','mean')).reset_index()
    export('real_summary',v.round(5).to_dict('records'))
    print(v.query('number==20').round(3).to_string(index=False))
if __name__=='__main__':paired()

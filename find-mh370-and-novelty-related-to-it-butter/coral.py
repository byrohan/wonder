"""Check the early cooling against NOAA CoralTemp 5 km nighttime analysis."""
from wake import *
URL='https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/v3.1_op/nc/v1.0/daily/sst/2015/'
def inputs_crw():
    for i in range(-10,23):
        dt=date(2015,2,25)+timedelta(days=i)
        name=dt.strftime('coraltemp_v3.1_%Y%m%d.nc')
        yield i,fetch('crw/'+name,URL+name)
if __name__=='__main__':
    for i,p in inputs_crw():
        print(i,p,flush=True)
def crw():
    data=[];rows=[]
    for i,p in inputs_crw():
        with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
        rows.append(dict(name=p.name,sha256=h))
        with Dataset(p) as a:
            dt=num2date(a['time'][:],a['time'].units)[0].strftime('%Y-%m-%d')
            assert dt==str(date(2015,2,25)+timedelta(days=i))
            x=a['lon'][:].data;y=a['lat'][:].data
            xi,xj=x.searchsorted([50.,85.]);yi,yj=y.searchsorted([-36.,-17.])
            assert a['analysed_sst'].units=='degrees_Celsius'
            data.append(a['analysed_sst'][0,yi:yj,xi:xj].filled(np.nan))
    export('crw_inputs',rows)
    return RegularGridInterpolator((np.arange(-10,23),y[yi:yj],x[xi:xj]),np.stack(data),bounds_error=False)
def compare():
    b=crw()
    a=pd.read_csv('results/movie_positions.csv').query('colour=="red" and day<=15').copy()
    d,x,y=[a[c].to_numpy() for c in ('day','lon','lat')]
    validation=[]
    for source,o in [('OISST',ocean(2015)),('CoralTemp',b)]:
        u,l,m=parts(o,d,x,y)
        print(source,u.round(2),round(l[2],3),round(m[2],3),round(u[-1]-u[0],3))
        for i in range(1,16):
            validation.append(dict(source=source,day=i,old=round(u[i-1],4),new=round(u[i],4),
                       delta=round(u[i]-u[i-1],4),local=round(l[i-1],4),motion=round(m[i-1],4)))
    export('crw',validation)
    r=pd.read_csv('results/argo_revisit.csv')
    t=(pd.to_datetime(r.time)-pd.Timestamp('2015-02-25'))/pd.Timedelta(days=1)
    r['crw_sst']=b((np.floor(t),r.lat,r.lon))
    print(r[['time','celsius','crw_sst','oisst_date']].round(3).to_string(index=False))
    export('crw_argo',r.round(4).to_dict('records'))
if __name__=='__main__':compare()

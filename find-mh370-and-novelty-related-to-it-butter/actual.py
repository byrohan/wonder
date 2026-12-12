"""Real-buoy challenge for recovering a February position from temperatures."""
from hydrography import *
from forcing import X,Y,F
from wake import ocean
from lepas import isotope
URL=BUOY.split('&')[0]
def buoy(year):
    qry=URL+f'&time>={year}-01-10T00:00:00Z&time<={year}-05-01T18:00:00Z&latitude>=-43&latitude<=-9&longitude>=42&longitude<=107'
    f=fetch(f'buoy/{year}.csv',qry)
    a=pd.read_csv(f,skiprows=[1],dtype={'ID':str})
    assert len(a)>0 and not a.duplicated(['ID','time']).any()
    a['date']=pd.to_datetime(a.time,utc=True).dt.tz_localize(None)
    return f,a
def download():
    rows=[]
    for year in [2015,2012,2013,2014,2016,2017]:
        f,a=buoy(year)
        with f.open('rb') as src:h=hashlib.file_digest(src,'sha256').hexdigest()
        row=dict(year=year,rows=len(a),instruments=a.ID.nunique(),sha256=h)
        print(row,flush=True)
        rows.append(row)
    export('buoy_inputs',rows)
if __name__=='__main__':download()

from scipy.interpolate import RegularGridInterpolator
from scipy.spatial.distance import cdist
from fleet import factors
from coral import crw
def truth(year):
    _,a=buoy(year)
    d0=pd.Timestamp(f'{year}-02-25')
    a['idx']=((a.date-d0)/pd.Timedelta(hours=6)).astype(int)
    win=a[a.idx.between(0,63)].sort_values(['ID','idx'])
    rows=[]
    for id,g in win.groupby('ID'):
        if len(g)!=64 or not np.isfinite(g.sst).all():continue
        p=g.iloc[0]
        if not (48<=p.longitude<100 and -40<=p.latitude<-14):continue
        drogue=pd.to_datetime(p.drogue_lost_date,utc=True)
        status='unknown' if pd.isna(drogue) else ('lost' if drogue.tz_localize(None)<=d0 else 'attached_or_later_loss')
        rows.append((id,status,p.longitude,p.latitude,g.sst.to_numpy().reshape(16,4).mean(1)))
    return rows
def gridpaths(year):
    c=np.load(F/f'current15_{year-1}.npy',mmap_mode='r')
    index=int((np.datetime64(f'{year}-02-25')-np.datetime64(f'{year-1}-03-06'))/np.timedelta64(1,'D'))
    grid=c[index-1:index+17].astype(float)
    grid[grid==32767]=np.nan
    grid*=.001*factors(4)[None,:,None,:]*.25
    f=RegularGridInterpolator((np.arange(-1,17)+.5,Y,X),grid,bounds_error=False)
    lon,lat=np.meshgrid(np.arange(48.125,100,.25),np.arange(-39.875,-14,.25))
    xy=np.c_[lon.ravel(),lat.ravel()]
    pos=[xy]
    for step in range(60):
        t=(step+.5)*.25
        v=f((t,xy[:,1],xy[:,0]))
        mid=xy+.5*v
        xy=xy+f((t,mid[:,1],mid[:,0]))
        if (step+1)%4==0:pos.append(xy)
    return np.stack(pos,axis=1)
def verify_year(year,method,source,o,paths,rows):
    if method=='stationary':paths=np.broadcast_to(paths[:,:1],paths.shape)
    mapped=o((np.arange(16),paths[:,:,1],paths[:,:,0]))
    ok=np.isfinite(mapped).all(axis=1)
    cand=paths[ok,0]
    day=isotope()[0]['days2-25'].to_numpy(int)
    day=day[day<=15]
    if source=='CoralTemp':rows=[r for r in rows if 51<=r[2]<84 and -35<=r[3]<-18]
    z=np.stack([r[4] for r in rows])
    shifts=[('start',[0]),('first15',day),('mean',None),('centred',day),('unrelated',day)]
    for label,j in shifts:
        x,y=(z.mean(1,keepdims=True),mapped[ok].mean(1,keepdims=True)) if j is None else (z[:,j],mapped[ok][:,j])
        if label=='centred':x,y=x-x.mean(axis=1,keepdims=True),y-y.mean(axis=1,keepdims=True)
        if label=='unrelated':x=np.roll(x,1,axis=0)
        d=cdist(x,y)/np.sqrt(x.shape[1])
        for r,loss in zip(rows,d):
            id,status,lon,lat,u=r
            j=np.argsort(loss)
            km=closest(cand[:,0],cand[:,1],lon,lat)
            for k in [1,20,80]:
                pred=cand[j[:k]].mean(0)
                yield dict(year=year,source=source,motion=method,features=label,number=k,ID=id,drogue=status,
                           origin_lon=round(lon,4),origin_lat=round(lat,4),n_cells=len(cand),km=round(float(closest(*pred,lon,lat)),3),
                           base_km=round(float(closest(*cand.mean(0),lon,lat)),3),
                           nearest_true_grid_km=round(float(km.min()),3),best_loss=round(loss[j[0]],4),
                           any200=bool(km[j[:k]].min()<200),fraction200=round(float(np.mean(km[j[:k]]<200)),4))
def verify_all():
    from forcing import currents
    currents(15)
    results=[]
    for year in range(2013,2018):
        rows=truth(year)
        print(year,len(rows),flush=True)
        paths=gridpaths(year)
        for source,o in [('OISST',ocean(year))]+([('CoralTemp',crw())] if year==2015 else []):
            for model in ['stationary','current']:
                results.extend(verify_year(year,model,source,o,paths,rows))
    df=pd.DataFrame(results)
    v=df.groupby(['source','motion','features','number'],sort=True).agg(records=('ID','size'),instruments=('ID','nunique'),med_km=('km','median'),
        baseline_km=('base_km','median'),mean_km=('km','mean'),within_200=('km',lambda a:np.mean(a<=200)),any200=('any200','mean')).reset_index()
    export('buoy_summary',v.round(5).to_dict('records'))
    # Per-buoy results aid paired comparisons. No raw trajectory redistribution.
    export('buoy_errors',results)
    print(v.query('number==20').round(3).to_string(index=False))
if __name__=='__main__':verify_all()

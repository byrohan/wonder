"""Follow up an exploratory ship-light search by testing daily movement along arc."""
from compact import lights, png, ROOT, np, pd, export
from profiles import frame, SITES, arc
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
from passes import by_day, Point
from datetime import datetime,timedelta
from grid import GEOD,RESULTS

def coordinates(lon,lat):
    # Tangent-plane coordinates, then closest-point projection on a spline
    # through arc nodes, up to ~340 km from the centre of the tile.
    t,along,nw,_=frame(SITES[7])
    a=arc()
    a=a[(a[:,1]>-41.5)&(a[:,1]<-33)]
    basis=np.c_[along,nw]
    w=np.array(t.transform(*a.T)).T@basis/1e3
    spline=CubicSpline(*w.T)
    x,y=(np.array(t.transform(lon,lat)).T@basis/1e3).T
    q=x.copy()
    for _ in range(4):
        slope=spline(q,1)
        q-=(q-x+(spline(q)-y)*slope)/(1+slope*slope+(spline(q)-y)*spline(q,2))
    return q,np.hypot(q-x,spline(q)-y)*np.sign(y-spline(q))

def extract():
    rec=[]
    tmp=ROOT/'normalized'
    tmp.mkdir(exist_ok=True)
    for f in sorted(ROOT.glob('201?-??-??.png')):
        day=f.stem
        if day>'2016-10-22':continue
        buf=tmp/(day+'.npy')
        if not buf.exists():np.save(buf,lights(day,n=12))
        for k,(x,y,s,v,r) in enumerate(np.load(buf)):
            rec.append(dict(day=day,rank=k+1,lon=x,lat=y,contrast=s,delta=v,brightness=r))
    tab=pd.DataFrame(rec)
    tab['along'],tab['offset']=coordinates(tab.lon.values,tab.lat.values)
    return tab

def network(df,days):
    # Table of all possible pairings before applying calendar order.
    # Query neighbours of both windows in coordinates scaled to unit rectangles.
    site=coordinates(*map(np.atleast_1d,SITES[7]))[1][0]
    a=df[(np.abs(df.offset)<=60)&(df.day.isin(days))].reset_index(drop=True)
    pts=a[['along','offset']].to_numpy()/[27.5,3.]
    tree=cKDTree(pts)
    ma=tree.sparse_distance_matrix(cKDTree(pts+[122.5/27.5,0]),1,p=np.inf,output_type='ndarray')
    i,j=ma['i'],ma['j']
    ix=pd.Index(days).get_indexer(a.day)
    first,second=ix[i],ix[j]
    win=abs(first-second)==1
    rank=np.maximum(a['rank'].values[i],a['rank'].values[j])
    tight=abs(a.offset.values-site)<=3
    focal=tight[i]&tight[j]&(a.along.values[i]*a.along.values[j]<=0)
    crosses=a.along.values[i]*a.along.values[j]<=0
    uu=a.loc[np.where(first[win]<second[win],i[win],j[win])].reset_index(drop=True).add_suffix('_1')
    vv=a.loc[np.where(first[win]<second[win],j[win],i[win])].reset_index(drop=True).add_suffix('_2')
    pairs=pd.concat([uu,vv],axis=1)
    pairs['focal']=focal[win]
    pairs['top']=rank[win]
    pairs['change_km']=pairs.offset_2-pairs.offset_1
    pairs['distance_km']=GEOD.inv(pairs.lon_1.values,pairs.lat_1.values,pairs.lon_2.values,pairs.lat_2.values)[2]*.001
    pairs=pairs.sort_values(['day_1','top','day_2'])
    graphs={}
    for r in (1,5,12):
        for name,cond in [('all',True),('crosses',crosses),('focal',focal)]:
            graph=np.zeros((len(days),len(days)),bool)
            sel=(rank<=r)&cond
            graph[first[sel],second[sel]]=True
            graphs[r,name]=graph|graph.T
    return pairs,graphs

def times(pairs):
    cmr=by_day()
    hours=[]
    for row in pairs.itertuples():
        def passes(day,x,y):
            return sorted({datetime.fromisoformat(start[:19])+timedelta(minutes=3)
                            for t,poly,start,name in cmr.get(day,[]) if poly.covers(Point(x,y))})
        t1,t2=passes(row.day_1,row.lon_1,row.lat_1),passes(row.day_2,row.lon_2,row.lat_2)
        speeds=[row.distance_km/1.852*3600/(j-i).total_seconds()for i in t1 for j in t2]
        hours.append(dict(utc_1='|'.join(x.strftime('%H:%M') for x in t1),utc_2='|'.join(x.strftime('%H:%M') for x in t2),
                       min_kn=min(speeds,default=np.nan),max_kn=max(speeds,default=np.nan)))
    return pd.concat([pairs.reset_index(drop=True),pd.DataFrame(hours)],axis=1)

def compare(days,graphs,n=10000):
    rng=np.random.default_rng(346101)
    rows=[]
    for tag in ('all','month'):
        vals={k:[]for k in graphs}
        _,m=np.unique([s[:7] for s in days],return_inverse=True)
        for start in range(0,n,500):
            z=rng.random((min(500,n-start),len(days)))
            if tag=='month':z+=m
            order=z.argsort(axis=1)
            for k,g in graphs.items():
                vals[k].extend(g[order[:,:-1],order[:,1:]].sum(axis=1))
        for (rank,scope),g in graphs.items():
            obs=int(np.diag(g,1).sum())
            counts=np.asarray(vals[rank,scope])
            rows.append(dict(shuffle=tag,top=rank,area=scope,days=len(days),observed=obs,mean=counts.mean(),
                    q95=np.percentile(counts,95),fraction=(1+int((counts>=obs).sum()))/(1+n)))
    return pd.DataFrame(rows)

def run(end='2016-10-22'):
    table=extract()
    days=pd.date_range('2014-10-05',end).strftime('%Y-%m-%d').tolist()
    assert all(png(k,'28_59').exists() for k in days),'run night.py first'
    print('Days with peaks vs all',table[table.day.isin(days)].day.nunique(),len(days))
    pairs,graphs=network(table,days)
    out=times(pairs)
    print(out.query('top<=5|focal')[['day_1','top','contrast_1','contrast_2','along_1','along_2','offset_1','offset_2','focal','min_kn','max_kn']].round(2).to_string(index=False))
    test=compare(days,graphs,10000)
    print(test.round(4).to_string(index=False))
    if end=='2016-10-22':
        test.to_csv(RESULTS/'sweep_test.csv',index=False)
        out.round(6).to_csv(RESULTS/'sweep_pairs.csv',index=False)
        table.round(6).to_csv(RESULTS/'sweep_peaks.csv',index=False)
if __name__=='__main__':run()

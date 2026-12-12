"""Use official NASA metadata and test physical, time and grid sensitivity of the image pairing."""
from .short_drift import *
from .download import get
from .buoy_check import pairs
import json,sys,time
def capture():
    rows=[]
    for r,poly in records():
        id=r['id'];url='https://cmr.earthdata.nasa.gov/search/concepts/'+id+'.umm_json'
        v=json.loads(get('record_'+id+'.umm',url,limit=1_000_000).read_bytes())
        assert v['GranuleUR']==r['title']
        p=dict(granule=id,utc=v['TemporalExtent']['SingleDateTime'],strip=r['title'].split('_')[2],part=r['title'].split('_')[-1],
               cloud_raw=v.get('CloudCover'),access=v['AccessConstraints']['Value'])
        for item in v['AdditionalAttributes']:
            p[item['Name']]=float(item['Values'][0])
        rows.append(p)
    q=pd.DataFrame(rows)
    q.to_csv(R/'wv_details.csv',index=False)
    print(q.groupby('strip').agg({'Mean Ground Sample Distance':['min','max'],'Maximum Angle Off Nadir':['min','max']}))
def precision(models=('glob',)):
    one,two=swaths()
    out=[];stats=[];lookup=[]
    for model in models:
        for name in CONFIG:
            for increment,step,cen in [(500.,3,.5),(250.,3,.5),(250.,1,.5),(250.,1,0.)]:
                # Independent pass through places in the *first* swath.
                a,b=inside(one,increment)
                x,y=integrate(a,b,WV1,WV2,name,model=model,step=step,cen=cen)
                e,n=ne(x,y)
                assert np.all(np.isfinite(e+n))
                hits=sh.contains_xy(two,e,n)
                wr=0;alias=0
                if hits.any():
                    # Reverse advection is a diagnostic of a deterministic model only.
                    u,v=integrate(a[hits],b[hits],WV1,CRASH,name,model=model,step=step,cen=cen)
                    d=np.abs(distance(u,v));d2=np.abs(distance(u,v,'ga'))
                    wr=int(((d<46.3)&(d2<46.3)).sum())
                    alias=int((d<46.3).sum())
                dis=errors(a,b,x,y)
                out.append(dict(product=model,mode=name,pitch_m=increment,step_hr=step,centre=cen,
                       sampled=len(a),hits=hits.sum(),km2=hits.sum()*(increment/1000)**2,share_pct=hits.mean()*100,
                       arc_hits=alias,both_arc_hits=wr,median_e_km=np.median(dis[:,0]),median_n_km=np.median(dis[:,1])))
                if (increment,step,cen)!=(250.,1,.5):continue
                # Cell centroids also locate contributing image parts, allowing for tile overlap.
                for i,(raw,p) in enumerate(records()):
                    is_first=raw['time_start'].startswith('2014-03')
                    z=sh.contains_xy(p,a[hits],b[hits])if is_first else sh.contains_xy(p,x[hits],y[hits])
                    lookup.append(dict(product=model,mode=name,granule=raw['id'],part=raw['title'].split('_')[-1],passage=1 if is_first else 2,cells=int(z.sum())))
                # Independent empirical residual stress. Apply the endpoint error
                # of one *whole* buoy per replicate as a common 3-day translation.
                u=pd.read_csv(R/'wv_drifter.csv')
                k=u[(u.model==model)&(u.d0>20)&(u.state=='on')&(u['mode']=='15m')&(u.year==2014)].dropna(subset=['east_km','north_km'])
                for bu in k.itertuples():
                    frac=sh.contains_xy(two,e+1000*bu.east_km,n+1000*bu.north_km).mean()
                    stats.append(dict(product=model,mode=name,instrument=bu.instrument,fraction=frac))
            print(model,name,round(out[-2]['share_pct'],3),flush=True)
    for k,v in [('retention',out),('shift',stats),('lookup',lookup)]:
        pd.DataFrame(v).to_csv(R/('wv_'+k+'.csv'),index=False,float_format='%.6f')
if __name__=='__main__':
    if 'metadata' in sys.argv:capture()
    else:precision(['glob','g12']if (D/'g12.npz').exists()else ['glob'])

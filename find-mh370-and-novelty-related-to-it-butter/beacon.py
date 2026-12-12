"""Date-matched transfer test using only the top peak per tile."""
from night import *
from timing import compare, contacts
from grid import GEOD
from datetime import datetime
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.optimize import linear_sum_assignment
import pandas as pd
def controls():
    ts=compare()
    for r in contacts():
        name=r['CONTACT_RE']
        if name not in ts or 'Hugin' in r['ACOUSTIC_S']:continue
        # Estimate where a surface light would be 6 km ahead of tow, uniform 2.75 kn.
        # Every point sensor location is used as a proxy for tow position before extrapolation.
        t=ts[name]['contact_timestamp']
        evening=(t-timedelta(hours=7.5)).date()
        dt=(datetime.combine(evening,datetime.min.time())+timedelta(hours=19.5)-t).total_seconds()/3600
        lon,lat=r['lonlat']
        az=r['HEADING_D']
        x,y,_=GEOD.fwd(lon,lat,az,6000+2.75*1852*dt)
        i,j=int((x+180)//4.5),int((90-y)//4.5)
        yield dict(contact=name,date=str(evening),tile=f'{j}_{i}',original_x=lon,original_y=lat,
                   dt=dt,heading=az,pred_lon=x,pred_lat=y,test=(i!=59 or j!=28))
def png(day,tile):
    code=tile if tile!='28_59' else ''
    return ROOT/(code+('_' if code else '')+str(day)+'.png')
def acquire():
    rows=[]
    for r in controls():
        p=png(r['date'],r['tile'])
        if not p.exists():
            time.sleep(3.5)
            a=requests.get(BASE+r['date']+'/1km/6/'+r['tile'].replace('_','/')+'.png',timeout=60)
            a.raise_for_status()
            with Image.open(io.BytesIO(a.content)) as im:
                assert im.size==(512,512)
                im.verify()
            p.write_bytes(a.content)
        rows.append(dict(date=r['date'],tile=r['tile'],sha256=sha256(p.read_bytes()).hexdigest()))
    export('control_tiles',rows)
def peaks(day,tile='28_59',n=1):
    z=np.array(Image.open(png(day,tile)).convert('RGBA'),float)
    v=z[:,:,0]
    score=gaussian_filter(v,.8)-gaussian_filter(v,3)
    # Flag boundaries of missing swaths and discard their neighbourhood.
    score[maximum_filter(z[:,:,3]<255,size=17)]=-np.inf
    if not np.isfinite(score).any():return np.empty((0,4))
    if n==1:
        k=np.array([score.argmax()])
    else:
        keep=np.flatnonzero((score==maximum_filter(score,size=11))&np.isfinite(score))
        k=keep[np.argsort(score.flat[keep])[::-1][:n]]
    row,col=np.unravel_index(k,score.shape)
    j,i=map(int,tile.split('_'))
    return np.c_[i*4.5-180+(col+.5)*STEP,90-j*4.5-(row+.5)*STEP,score[row,col],v[row,col]]
def sep(x,y,a,b):
    x,y,a,b=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(a,float),np.asarray(b,float))
    return GEOD.inv(x,y,a,b)[2]*.001
def test():
    rng=np.random.default_rng(337721)
    df=pd.DataFrame(controls())
    rows=[];totals=[]
    for test in [True,False]:
        paths=df[df.test==test]
        # Null preserves all evaluation coordinates, shares one daily peak between
        # same-day controls and permutes whole images between dates within each tile.
        scores=np.zeros(100000,dtype=int)
        actual=0;nd=0
        for tile,g in paths.groupby('tile'):
            days=np.unique(g.date)
            s=np.full((len(days),len(days)),np.inf)
            for j,d in enumerate(days):
                p=peaks(d,tile)
                if not len(p):continue
                lon,lat,amp,raw=p[0]
                for i,h in enumerate(days):
                    q=g[g.date==h]
                    km=sep(q.pred_lon,q.pred_lat,lon,lat)
                    s[i,j]=km.min()
                    if i==j:
                        for row,dis in zip(q.to_dict('records'),km):
                            rows.append({**row,'peak_lon':lon,'peak_lat':lat,'contrast':amp,'value':raw,'km':dis})
            actual+=int((s.diagonal()<=10).sum())
            nd+=len(days)
            for batch in range(0,len(scores),10000):
                perm=rng.random((10000,len(days))).argsort(axis=1)
                scores[batch:batch+len(perm)]+=(s[np.arange(len(days)),perm]<=10).sum(axis=1)
        totals.append(dict(test=test,contacts=len(paths),tile_dates=nd,hits=actual,null_mean=scores.mean(),
                           rank=(1+(scores>=actual).sum())/(len(scores)+1)))
    export('light_checks',pd.DataFrame(rows).round(6).to_dict('records'))
    export('light_rank',totals)
    print(totals)
    print(pd.DataFrame(rows).query('km<20')[['contact','date','tile','test','peak_lon','peak_lat','km']].to_string(index=False))
if __name__=='__main__':
    acquire()
    test()

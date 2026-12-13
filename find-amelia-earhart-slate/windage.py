"""Add explicitly hypothetical leeway to paired displacement histories."""
from datetime import datetime
from functools import lru_cache
import numpy as np
import pymupdf
from scipy.ndimage import map_coordinates
from sources import fetch
import reanalysis
from sample import Archive, CENTERS, by_group
from sea import H, tiles, ship, tracks, END
from replay import evaluate, STATS
from compare import save
from dusk import EPOCH


@lru_cache(None)
def grid(spread=False):
    start,lat,lon,_,vel=reanalysis.load(spread=spread)
    assert start==np.datetime64('1937-07-01T00') and len(vel)==153
    assert np.all(np.diff(lat)==1) and np.all(np.diff(lon)==1)
    return lat,lon,vel


def field(t,xy,spread=False):
    lat,lon,vel=grid(spread)
    xy=np.asarray(xy)
    x,y=np.moveaxis(xy/60+H,-1,0)
    clock=(t+24+20+13/60)/3
    u=np.array(np.broadcast_arrays(clock,y-lat[0],x-lon[0]))
    edge=np.any((u.reshape(3,-1)<0)|(u.reshape(3,-1)>np.array(vel.shape[:3])[:,None]-1),axis=0)
    return np.stack([map_coordinates(v,u,order=1,mode='nearest') for v in np.moveaxis(vel,-1,0)],axis=-1),edge


def observed():
    times=[]; vectors=[]
    directions=dict(e=90,ese=112.5,sse=157.5,se=135,sexe=123.75,wsw=247.5,s=180)
    with pymupdf.open(fetch('weather.pdf')) as doc:
        for page in doc:
            for line in page.get_text().splitlines():
                if not line.startswith('ITASCA') or not '1937070219'<=line[8:20]<'1937070421':continue
                when=datetime.strptime(line[8:20],'%Y%m%d%H%M')
                dt=(when-EPOCH).total_seconds()/3600
                if not -1<dt<49:continue
                wind=line[76:92].split()
                if len(wind)!=2:continue
                d,s=wind
                times.append(dt)
                vectors.append(-float(s)*tracks.unit(directions[d]))
    assert len(times)==50 and np.allclose(np.diff(times),1)
    return np.asarray(times),np.asarray(vectors)


def check():
    t,w=observed()
    p=ship('ITASCA')
    # Hold the departure proxy fixed before the cutter got under way.
    u=tracks.interp(p[:,:3],t)
    ref,e=field(t,u)
    print('Wind input check. Jacobson Itasca observations vs 20CRv3 at cutter coordinates')
    print('Position range',np.round(u.min(0),1),np.round(u.max(0),1))
    spread=field(t,u,True)[0]
    for lo,hi in [(0,12),(12,24),(24,36),(36,48),(0,48)]:
        i=(t>lo)&(t<hi)
        err=ref[i]-w[i]
        print(lo,hi,'obs vs estimated knots (east,north)',w[i].mean(0).round(2),
              ref[i].mean(0).round(2),'rmse',np.sqrt(np.mean(err**2,axis=0)).round(2),
              'mean spread',spread[i].mean(0).round(2))
    print('largest hourly differences and wind vectors')
    for j in np.argsort(np.linalg.norm(w-ref,axis=1))[-4:]:
        print(round(t[j],3),'h from last call',w[j].round(2),ref[j].round(2))
    for k,c in CENTERS.items():
        a=np.repeat(c[None,:],48,axis=0)
        print(k,'first and second day mean winds at origin',field(np.arange(.5,48),a)[0].reshape(2,24,2).mean(1).round(2).tolist())


def offset(paths,center,fraction,turn=0.,delay=0.,kind='grid',step=3):
    """Explicit midpoint for the added motion, base displacement linear by 6 h."""
    n,m,_=paths.shape
    assert 6%step==0
    if fraction==0:return paths,0.
    if kind=='ship':
        times,obs=observed()
        assert delay+6*(m-1)<=times[-1]
    def sample(t,xy):
        return field(t,xy)
    # Rotation in the east,north frame. Positive turn is counterclockwise.
    a=np.radians(turn)
    rot=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])*fraction
    if kind=='ship':
        # Integrate piecewise linear ship winds exactly between six-hour knots.
        knots=delay+6*np.arange(m)
        ts=np.unique(np.r_[knots,times[(times>delay)&(times<knots[-1])]])
        v=np.column_stack([np.interp(ts,times,row) for row in obs.T])
        d=np.diff(ts)[:,None]*(v[:-1]+v[1:])/2
        delta=np.vstack([[0.,0.],np.cumsum(d,axis=0)])[np.searchsorted(ts,knots)]
        return paths+delta@rot,0.
    carry=np.zeros((n,2))
    output=paths.copy()
    edges=0
    for j in range(m-1):
        vel=(paths[:,j+1]-paths[:,j])/6
        for h in range(0,6,step):
            t=delay+j*6+h
            xy=center+paths[:,j]+h*vel+carry
            v,e=sample(t,xy)
            mid=xy+step*.5*(vel+v@rot)
            u,f=sample(t+step*.5,mid)
            edges+=e.sum()+f.sum()
            carry+=step*(u@rot)
        output[:,j+1]+=carry
    return output,100*edges/(2*n*(m-1)*6/step)


def trials():
    z=Archive()
    g=tiles(20)
    out=[]
    for group in [('A','B'),('N','E','E2')]:
        ix=np.unique(np.concatenate([z.select(CENTERS[k]) for k in group]))
        p=z.paths(ix)
        for kind,scale,angle,step in [('grid',f,deg,3) for f in (0,1,2,3) for deg in ((0,) if not f else (0,20,-20))]+[
            ('ship',1,0,1),('ship',2,0,1),('ship',3,0,1),('grid',3,0,1)]:
            h=48 if kind=='ship' else END
            print(kind,scale,angle,'step',step,'h',h,*group,flush=True)
            for k in group:
                gridpos=g[list(CENTERS).index(k)]
                base=p[:,:9] if h==48 else p
                moved,edge=offset(base,CENTERS[k],.01*scale,angle,kind=kind,step=step)
                val=evaluate(moved,gridpos,hours=h)
                if h==48:val[:,4:]=np.nan
                means=100*by_group(val,z.ids[ix]).mean(0)
                q=by_group(moved[:,8]-p[:,8],z.ids[ix]).mean(0)
                out.append(dict(box=k,source=kind,leeway=scale,turn=angle,step=step,
                                east48=q[0],north48=q[1],edge_percent=edge,**dict(zip(STATS,means))))
                print(k,'extra at 48 h',q.round(2),'24h 48h 7d total',means[[1,3,5,9]].round(2),'% clamped',round(edge,3))
    save(out,'windage.csv')


if __name__=='__main__':
    check()
    trials()

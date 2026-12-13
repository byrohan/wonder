"""Fresh verification around two sites from R4 and three grid examples."""
from itertools import product
from season_score import ALL,FIVE,first
from season import *

PROBES={'R4N':(94.45410,-33.87390),'R4S':(87.82790,-37.94154)}
STRESS={'peak':1058,'trough':1664,'on_arc':1012,'example':0}
K=4096
FRESH=991037
TIMES=(0,6,12)


def points():
    rows=[]
    for name,(lon,lat) in PROBES.items():
        for r in (0,2,10,25):
            for az in (range(0,360,45) if r else [0]):
                x,y,_=WGS.fwd(lon,lat,az,r*1000)
                rows.append((name,r,az,x,y))
    p=sources()[0]
    for tag,j in STRESS.items():rows.append((tag,0,0,*p[j]))
    return pd.DataFrame(rows,columns=['site','radius_km','azimuth','lon','lat'])


def keys():
    yield from cases()
    for law in ('passive','waves'):
        for m,d,s in product(MODELS,(0,15),NOISE):
            yield m,d,s,law


def assess(t,key,draw,kwargs):
    m,d,s,law=key
    p=t[['lon','lat']].to_numpy()
    h=[]
    q=[]
    for start in range(0,len(t),10):
        z,lost=rollout(p[start:start+10],key,draw,TIMES,**kwargs)
        h.append(z)
        q.append(lost)
    b=np.concatenate(h,axis=1)
    lost=np.concatenate(q)
    raw=b&ALL
    distinct=raw!=0
    unique=first(b)
    nr=np.bitwise_count(raw)
    out=t.copy()
    out['model']=m
    out['depth']=d
    out['rms_km']=s
    out['law']=law
    out['n']=len(draw[0])
    out['missing']=(lost!=0).sum(axis=1)
    for j,hr in enumerate(TIMES):
        out[f'h{hr:02}']=distinct[j].sum(axis=-1)
        out[f'days{hr:02}']=nr[j].sum(axis=-1)
    out['ever_five']=((raw[1]&FIVE)!=0).sum(axis=-1)
    out['repeat']=(nr[1]>1).sum(axis=-1)
    out['march18']=((raw[1]>>11)&1).sum(axis=-1)
    out['march19']=((raw[1]>>12)&1).sum(axis=-1)
    out['without19']=((raw[1]&~np.uint64(1<<12))!=0).sum(axis=-1)
    out['no19_anytime']=((raw&~np.uint64(1<<12))!=0).any(axis=0).sum(axis=1)
    out['without_five']=((raw[1]&~FIVE)!=0).sum(axis=-1)
    for day in range(21,26):out['d'+str(day)]=((raw[1]>>day)&1).sum(axis=-1)
    out['first']=(unique[1]!=0).sum(axis=-1)
    # Lower: at least one date on which all three samples land in the first-only
    # areas. Upper: at least one sample on any date in the unfiltered layer.
    out['stable']=(np.bitwise_and.reduce(unique,axis=0)!=0).sum(axis=-1)
    out['anytime']=np.logical_or.reduce(distinct,axis=0).sum(axis=-1)
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--narrow',action='store_true')
    flags=parser.parse_args()
    setup()
    start=time.monotonic()
    t=points()
    tables=[]
    for k in keys():
        kw={} if flags.narrow else dict(prefix='check_',extra='waves' if k[3]=='waves' else 'april_wind')
        a=assess(t,k,draw_for(k,K,FRESH),kw)
        print(k,'lost',a.missing.sum(),'time',round(time.monotonic()-start,1),flush=True)

        tables.append(a)
    pd.concat(tables).to_csv(R/('focus_base.csv' if flags.narrow else 'focus.csv'),index=False,float_format='%.7f')

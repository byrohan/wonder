"""Cross-check three southern tow locations with a previously specified image rule."""
from .relight import *
from .phase_est import sections,X
from .terrain_grid import geo
from .test_offset import hidden
from . import tow_plan
import sys
PROBES=['V5448-06589','V5109-06856','V5805-05910','V4831-07939','V5655-06163','V6891-05414','V3603-08803']
def main(partial):
    root=D if partial else R
    table=pd.read_csv(root/'tow_plan.csv')
    y=table[(table['mode']=='box')&(table['shift']==150)]
    sites=sorted(set(PROBES)|set(y[y.consider&(y.min_pct>=.5)].key))
    layers=open_all()
    obs=[]
    for key in sites:
        lon,lat=geo(*map(int,key[1:].split('-')))
        make(key,lon,lat,'tow',layers)
        m=np.load(TILES/(key+'.npy'))
        r=y[y.key==key].iloc[0]
        raw=score(key)
        if raw is None:continue
        x,v,e,alt=estimate(raw);a,b,h=hidden(key)
        def dist(t):
            d=abs(t-r.se50)
            return min(d,abs(d-1700))
        mid=m[580:620,580:620]
        obs.append(dict(key=key,lon=lon,lat=lat,plan=r.se50,texture=x,hidden=h,NE=a,SW=b,error=dist(x),hidden_error=dist(h),
            score=v,margin=e,second=alt,tone=np.median(mid),spread=mid.std(),frac243=np.mean(mid==243),frac250=np.mean(mid>=250)))
    df=pd.DataFrame(obs);df.to_csv(root/'tow_texture.csv',float_format='%.7f',index=False)
    print(df[df.key.isin(PROBES)].round(3).to_string(index=False))
    for f in layers.values():f.close()
if __name__=='__main__':main('--partial'in sys.argv)

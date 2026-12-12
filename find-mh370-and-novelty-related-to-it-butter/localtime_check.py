"""Seasonal controls for the 2018 ship-light test, using the primary setting alone."""
from compact import candidates,lights,sep,np,pd,export
from shipcheck import ship
from datetime import timedelta
def check():
    tab=pd.DataFrame([v for vs in candidates().values()for v in vs])
    rng=np.random.default_rng(18271)
    dist={}
    for (day,tile),g in tab.groupby(['date','tile']):
        p=lights(day,tile,5)
        if len(p)==0:continue
        for d,h in tab[tab.tile==tile].groupby('date'):
            dist[d,day]=sep(h.lon.values[:,None],h.lat.values[:,None],p[None,:,0],p[None,:,1]).min()
    tab['period']=pd.to_datetime(tab.date)
    tests=[]
    for size in [None,28,14,7,4]:
        period=tab.tile if size is None else tab.tile+' '+((tab.period-pd.Timestamp('2018-01-01')).dt.days//size).astype(str)
        null=np.zeros(20000,int)
        observed=n=0
        for _,g in tab.groupby(period):
            dates=g.date.unique()
            if len(dates)<2:continue
            s=np.array([[dist.get((d,e),np.inf) for e in dates]for d in dates])<=5
            n+=len(s)
            observed+=s.trace()
            sel=rng.random((len(null),len(s))).argsort(axis=1)
            null+=s[np.arange(len(s)),sel].sum(axis=1)
        tests.append(dict(days_per_block=size or 'all',usable=n,observed=observed,mean=null.mean(),
                         maximum=null.max(),tail=(1+sum(null>=observed))/(len(null)+1)))
    print(pd.DataFrame(tests).round(5).to_string(index=False))
    export('ship_subsets',tests)
if __name__=='__main__':check()

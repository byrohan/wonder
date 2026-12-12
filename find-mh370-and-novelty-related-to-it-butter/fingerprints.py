"""Test conditional start regions and how temperature ranks depend on age and endpoint."""
from late import *
def get(year,name,age,r=200,n=256,seed=8752,sub=4):
    with np.load(namefile(year,name,age,n,seed,sub)) as a:
        t=a['T'].astype(float)
        inside=a['dist']<r
        sel=inside&np.isfinite(t).all(axis=1)
        info=dict(final=year+1,name=name,age=age,r=r,seed=seed,sub=sub,
                  launched=int(a['launched']),complete=a['complete'].sum(),near=inside.sum(),usable=sel.sum())
        x,y=a['launch'][sel].astype(float).T
        return info,x,y,t[sel],a['idx'][sel]
def metrics(t):
    day,temp,daily=target()
    u=interp1d(np.linspace(0,154,t.shape[1]),t,axis=1)(np.arange(155))
    e=u[:,day]-temp
    def rms(a):return np.sqrt((a*a).mean(axis=1))
    return {'knots':rms(e),'daily':rms(u-daily),'offset':e.std(axis=1),'early':rms(e[:,day<=15]),'later':rms(e[:,day>=24])},u[:,15]-u[:,0]
def summarize(year,name,age,r,**params):
    info,x,y,t,idx=get(year,name,age,r,**params)
    scores,c=metrics(t)
    # Longitude centre bins of 8 degrees, to be read as broad descriptive frequencies.
    bins=np.floor((x-48.)/8).astype(int)
    def row(s):
        return {**dict(zip(AREAS,np.bincount(bins[s],minlength=len(AREAS)).tolist())),
                'q10lon':round(np.quantile(x[s],.1),3),'medlon':round(np.median(x[s]),3),
                'q90lon':round(np.quantile(x[s],.9),3),'q10lat':round(np.quantile(y[s],.1),3),
                'medlat':round(np.median(y[s]),3),'q90lat':round(np.quantile(y[s],.9),3),
                'beyond_boundary':int((x[s]>70).sum()),'drop3':int((c[s]<=-3).sum()),
                'drop38':int((c[s]<=-3.8).sum()),'median_change':round(np.median(c[s]),4)}
    seq=[]
    for metric,score in scores.items():
        o=np.argsort(score)
        for pct in [1,5,10]:
            sel=o[:int(np.ceil(len(o)*pct/100))]
            seq.append({**info,'metric':metric,'pct':pct,'count':len(sel),'best':round(score[o[0]],5),
                        'cutoff':round(score[sel[-1]],5),'median_score':round(np.median(score),5),**row(sel)})
    return {**info,**row(np.arange(len(x)))},seq
def study(cases,radii=(100,200,300),prefix='late_',**params):
    raw=[];selections=[]
    for year,name,age in cases:
        for r in radii:
            data,seq=summarize(year,name,age,r,**params)
            raw.append(data)
            selections+=seq
    export(prefix+'coverage',raw)
    export(prefix+'fit',selections)
    df=pd.DataFrame(selections)
    z=df.query('final==2015 and age==154 and r==200 and pct==5 and metric=="knots"')
    print(z[['name','count','best','cutoff','q10lon','medlon','q90lon','medlat','beyond_boundary','drop3']+AREAS].to_string(index=False))
if __name__=='__main__':study(cases())

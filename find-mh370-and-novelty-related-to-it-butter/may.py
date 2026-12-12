"""Conditional continuation of the May 24–25 light pair. May 29 is exploratory."""
from sweep import *
from blocks import corners
from scipy.optimize import root
from compact import sep
def ll(u,v):
    def loss(t):
        a,b=coordinates(*map(np.atleast_1d,t))
        return (a[0]-u,b[0]-v)
    opt=root(loss,SITES[7])
    assert opt.success
    return opt.x
def projection():
    df=extract()
    dd=df.loc[(df.day>='2015-05-24')&(df.day<='2015-05-29')&(abs(df.offset-32)<2)].sort_values('day')
    assert len(dd)==3
    cmr=by_day()
    def times(k,x,y):
        return sorted(set(round(t,2) for t,p,*_ in cmr[k] if p.covers(Point(x,y))))
    a,b,c=list(dd.itertuples())
    t1,t2,t3=[times(q.day,q.lon,q.lat) for q in (a,b,c)]
    u=coordinates(*map(np.atleast_1d,corners()[20,'NW']))[0][0]
    speed=(a.along-b.along)/(24+t2[0]-t1[0])
    first=(b.along-u)/speed
    print('times',t1,t2,t3,'turn',u,'speed km/h',speed,'first h',first)
    rows=[]
    for end in t3:
        last=96+end-t2[0]-(c.along-u)/speed
        print('wait',last-first,'outward hours after May25 18:45',b.along/speed,'return after',last-u/speed)
        for idx in range(2,5):
            k='2015-05-'+str(24+idx)
            for t,p,*_ in cmr[k]:
                elapsed=24*(idx-1)+t-t2[0]
                if elapsed<first:at=b.along-speed*elapsed;off=b.offset
                elif elapsed>last:at=u+speed*(elapsed-last);off=c.offset
                else:at=u;off=(b.offset+c.offset)/2
                x,y=ll(at,off)
                if not p.covers(Point(x,y)):continue
                rows.append(dict(day=k,utc=t,finish_utc=end,along=at,offset=off,lon=x,lat=y))
    return rows
def score(r):
    k=r['day']
    z=lights(k,n=50000)
    d=sep(r['lon'],r['lat'],*z[:,:2].T)
    for a in (5,10,20):
        within=np.where(d<a)[0]
        if len(within):
            i=within[0]
            r['rank_'+str(a)]=i+1
            r['score_'+str(a)]=z[i,2]
            r['dist_'+str(a)]=d[i]
            r['peak_u_'+str(a)],r['peak_q_'+str(a)]=[q[0] for q in coordinates(*map(np.atleast_1d,z[i,:2]))]
    return r
if __name__=='__main__':
    out=pd.DataFrame([score(r) for r in projection()])
    print(out.round(2).to_string(index=False))
    out.round(6).to_csv(RESULTS/'may.csv',index=False)

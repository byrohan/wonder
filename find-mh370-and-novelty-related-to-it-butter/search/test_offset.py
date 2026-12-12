"""Sensitivity to central masking, using opposite end sections, and blocked permutations."""
from .phase_est import *
from contacts import pos
from lines import points,envelope
def hidden(key):
    v=sections(key)[4]
    arr=[]
    for which in ('near','far','both'):
        ds=[]
        for lo,hi in [(400,1000),(400,1600),(800,2000)]:
            indices=np.arange(60+lo//50,60+hi//50)
            if which=='near':indices=119-indices
            if which=='both':indices=np.r_[indices,119-indices]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning)
                z=np.nanmedian(v[indices,:],0)
            if np.isfinite(z[500:700]).mean()<.65:continue
            d=one(z)
            if d.max()<.015:continue
            ds.append(d/d.max())
        if not ds:arr.append(np.nan);continue
        d=np.mean(ds,0);d2=maximum_filter1d(filt(d,25),size=63)
        s=d+.45*(np.roll(d2,-340)+np.roll(d2,340))
        arr.append(estimate((s,d))[0])
    return arr
def check_lines():
    # Check signs against the ordinary numbered file paths where informative.
    out=[]
    for sign in [1,-1]:
        pts=points(sign)
        for r in pts:
            key='C%02d'%r['id'];raw=score(key)
            if raw is None:continue
            off=estimate(raw)[0]
            env=envelope([p for p in pts if p['id']!=r['id']])
            lo,hi=np.array(env)[:,r['number']-1]
            phi=lambda x: r['offset']-sign*x
            def gap(x):return max(lo-150-phi(x),phi(x)-hi-150,0.)
            out.append(dict(key=key,num=r['number']*sign,raw_range=r['distance'],guess=off,
                 excess=gap(off),opposite_excess=gap(-off),right_range=gap(np.sign(off)*r['distance']),
                 opposite_range=gap(-np.sign(off)*r['distance'])))
    return pd.DataFrame(out)
def margin(t):
    d=abs(t)
    return np.minimum(d,abs(d-1700))
def sample():
    rows=[]
    for key,lon,lat,k in samples():
        if k!='tow':continue
        raw=score(key)
        if raw is None:continue
        x,v,u,alt=estimate(raw)
        left,right,avg=hidden(key)
        m=margin(np.array([left-right,left-x,right-x,avg-x]))
        rows.append(dict(key=key,offset=x,score=v,gap=u,second=alt,end1=left,end2=right,hidden=avg,
                end_error=m[0],all_error=m.max(),change=m[3],arc_m=pos((lon,lat)),line_arc=pos((lon,lat))-x))
    z=pd.DataFrame(rows)
    z.to_csv(R/'offsets.csv',index=False,float_format='%.4f')
    t=pd.read_csv(R/'offset_test.csv').merge(z,on='key',how='left',suffixes=('','_2'))
    np.testing.assert_allclose(t.guess,t.offset)
    return z,t[t.dev==0].reset_index(drop=True)
def permutation(t):
    rng=np.random.default_rng(76576)
    r=t.measured.to_numpy()
    records=[]
    for grouping,cl in [('free',np.ones(len(t))),('block',t.base),('year',np.array([next(c['TIME'] for c in contacts()if c['id']==int(s[1:])).split(' ')[0].split('/')[-1]for s in t.key]))]:
        table=np.tile(r,(20000,1))
        for k in np.unique(cl):
            subset=cl==k
            table[:,subset]=rng.permuted(table[:,subset],axis=1)
        for label in ('offset','end1','end2','hidden'):
            x=abs(t[label].values)
            ok=np.isfinite(x)
            for met in (50,100,150):
                actual=(abs(r-x)<=met).sum()
                sims=(abs(table-x)<=met).sum(axis=1)
                records.append(dict(group=grouping,method=label,tol=met,tried=len(x),valid=ok.sum(),hits=actual,
                    shuffle=sims.mean(),ge=(sims>=actual).sum(),runs=len(sims),med=np.nanmedian(abs(x-r))))
    return pd.DataFrame(records)
def main():
    z,t=sample()
    p=permutation(t)
    p.to_csv(R/'offset_checks.csv',index=False,float_format='%.5f')
    print(p[p.tol==100].round(2).to_string(index=False))
    print('centred, hidden and matched',t[['key','abs_err','all_error','change']].round(1).to_string(index=False))
    print('selected',z[z.key.str.startswith('H')].nsmallest(10,'all_error').round(1).to_string(index=False))
    f=check_lines()
    f.to_csv(R/'offset_signs.csv',index=False,float_format='%.4f')
    print(f.round(1).to_string(index=False))
if __name__=='__main__':main()

"""Compare Z2 geometry against identical fields with random phase. Retest on new layouts."""
from .gp_layout import *
from . import atlas
def load(partial=False):
    t=choose()
    t=positions(t[t.layer==2].reset_index(drop=True))
    if partial:
        vv=[]
        for n in sorted(FOLDER.glob('run*.npz')):
            with np.load(n)as f:
                a=int(n.stem[3:])
                assert a==sum(map(len,vv))
                np.testing.assert_array_equal(t.iloc[a:a+len(f['ij'])][['row','col']],f['ij'])
                vv.append(f['v'])
        u=pd.DataFrame(np.vstack(vv),columns=columns())
    else:
        a=pd.read_csv(D/'gp_reg.csv')
        np.testing.assert_array_equal(t[['row','col']],a[['row','col']])
        u=a[columns()]
    z=pd.concat([t.iloc[:len(u)],u],axis=1)
    return z
def derive(z,n=2048):
    z=z.copy()
    z['key']=['V%04d-%05d'%(i,j) for i,j in zip(z.row,z.col)]
    z['valid']=z[[s+'_n'for s in SCENARIOS]].min(axis=1)>=n*.95
    z['limit']=z[['ga_est','ref_est']].abs().max(axis=1)
    for case in SCENARIOS:
        for tag in ['full','full_env','full_high','full_both','most']:
            name=case+'_'+tag
            assert ((z[name]>=0)&(z[name]<=z[case+'_n'])).all()
            z[name+'_pct']=100*z[name]/z[case+'_n'].replace(0,np.nan)
    z=z.copy()
    z['compact']=z[[case+'_full'+tag+'_pct'for case in ['plan','s150','s300']for tag in ['','_env','_high']]].min(axis=1)
    z['long_floor']=z[['compact','long_full_pct']].min(axis=1)
    z['minimum']=z[['long_floor','long_full_env_pct','long_full_high_pct']].min(axis=1)
    z['consistent']=z[[case+'_full_pct'for case in ['plan','s150','s300']]].min(axis=1)
    z['gain']=z.s150_full_pct-z.phase_full_pct
    z['robust_field']=z.compact
    z['wide_field']=z.long_floor
    return z
def summary(t):
    out=[]
    for group in ['study','control']:
        a=t[t.bounded&(t.group==group)];b=a[a.valid]
        for k in ['phase_full_pct','plan_full_pct','s150_full_pct','s300_full_pct','s150_full_high_pct','s150_full_env_pct','s150_full_both_pct','long_full_pct','compact','long_floor','minimum','consistent']:
            v=b[k]
            out.append(dict(group=group,metric=k,bounded=len(a),valid=len(b),positive=(v>0).sum(),ge1=(v>=1).sum(),ge5=(v>=5).sum(),ge10=(v>=10).sum(),mean=v.mean(),peak=v.max()))
    return pd.DataFrame(out)
def rank(t):
    p=t[t.valid&t.bounded&(t.group=='study')]
    out={}
    for lim in [10,15,25]:
        for tag in ['consistent','compact','minimum','s150_full_pct','long_floor']:
            for j,key in enumerate(atlas.spread(p[p.limit<lim],tag,10)):
                out.setdefault(key,[]).append(f'{tag}/{lim}/{j+1}')
    q=p[p.key.isin(out)].sort_values(['minimum','long_floor','compact','consistent','s150_full_pct'],ascending=False).copy()
    q['selection']=[' '.join(out[k])for k in q.key]
    return q.reset_index(drop=True)
def review(t):
    pics={}
    for limit in [10,15,25]:
        for tag in ['compact','long_floor','minimum','consistent']:
            for k in atlas.spread(t[t.screen&(t.either_nm<limit)],tag,2):
                pics.setdefault(k,[]).append(f'{tag}/{limit}')
    for tag in ['compact','long_floor','minimum','s150_full_pct','consistent']:
        for k in atlas.spread(t,tag,1):pics.setdefault(k,[]).append('before/'+tag)
    q=t[t.key.isin(pics)].copy()
    q['retained']=[' '.join(pics[k]) for k in q.key]
    return q
def main(partial):
    full=derive(load(partial))
    d=D if partial else R
    f=summary(full)
    f.to_csv(d/'gp_layout_summary.csv',index=False,float_format='%.6f')
    print(f[f.group=='study'].round(3).to_string(index=False))
    z=atlas.context(rank(full))
    z.to_csv(d/'gp_selections.csv',index=False,float_format='%.7f')
    a=review(z)
    a.to_csv(d/'gp_short.csv',index=False,float_format='%.7f')
    print(a[['key','lon','lat','nearline','cross_m','ga_nm','ref_nm','margin_m','missing_m','oi18_km','ship_km','screen','phase_full_pct','plan_full_pct','s150_full_pct','s300_full_pct','compact','long_floor','minimum']].round(3).to_string(index=False))
if __name__=='__main__':
    import sys
    main('--partial'in sys.argv)

"""Reduction of the large field experiment. Preserve site identity across partial batches."""
from . import regional,shortlist,support
from .terrain_grid import D,R,KEYS,gc,dem,geo
from grid import GEOD,open_all
import numpy as np,pandas as pd,sys,json
from pathlib import Path
from survey_arc import timing
from scipy.spatial import cKDTree
HERE=D/'atlas';HERE.mkdir(exist_ok=True)
POLICIES=['robust_field','wide_field','two_views','wide_raise']
def read(partial=False):
    z=regional.choose()
    if partial:
        saved=[]
        for name in sorted(regional.FOLDER.glob('units*.npz')):
            with np.load(name)as f:
                start=int(name.stem[5:])
                assert start==sum(map(len,saved))
                np.testing.assert_array_equal(z.iloc[start:start+len(f['idx'])][['row','col']].values,f['idx'])
                saved.append(f['v'])
        v=np.vstack(saved)
        z=pd.concat((z.iloc[:len(v)],pd.DataFrame(v,columns=regional.names())),axis=1)
    else:
        a=pd.read_csv(D/'regional.csv')
        np.testing.assert_array_equal(a[['row','col']].values,z[['row','col']].values)
        z=pd.concat([z,a[regional.names()]],axis=1)
    assert not z.duplicated(['row','col']).any()
    for name in ['box','wide','blur']:
        for col in ['full','full_high','full_env','full_cross','full_both','most','most_high','most_env','most_cross','most_both']:
            key=name+'_'+col
            assert ((z[key]>=0)&(z[key]<=z[name+'_n'])).all()
            z[key+'_pct']=z[key]*100/z[name+'_n'].replace(0,np.nan)
        for suffix in ['high','env','both']:assert (z[name+'_full']>=z[name+'_full_'+suffix]).all()
    z['valid']=z[['box_n','blur_n','wide_n']].min(axis=1)>=.95*4096
    z['limit']=z[['ga_est','ref_est']].abs().max(axis=1)
    z['key']=['V%04d-%05d'%(i,j) for i,j in zip(z.row,z.col)]
    z['robust_field']=z[['box_full_pct','box_full_high_pct','box_full_env_pct','blur_full_pct']].min(axis=1)
    z['wide_field']=z[['wide_full_pct','robust_field']].min(axis=1)
    z['two_views']=z['box_full_both_pct']
    z['wide_raise']=z[['wide_full_high_pct','wide_full_env_pct','blur_full_env_pct','robust_field']].min(axis=1)
    return z
def spread(q,metric,n,d=2500):
    picks=[]
    for r in q.sort_values([metric,'robust_field','row','col'] if metric!='robust_field' else [metric,'row','col'],ascending=False).itertuples():
        if r._asdict()[metric]<=0:break
        if any(GEOD.inv(r.lon,r.lat,p.lon,p.lat)[2]<d for p in picks):continue
        picks.append(r)
        if len(picks)==n:break
    return [r.key for r in picks]
def select(t):
    a=t[(t.valid)&(t.group=='study')]
    picks={}
    for limit in [10,15,20,25]:
        q=a[a.limit<limit]
        for tag in POLICIES:
            for j,key in enumerate(spread(q,tag,15)):
                picks.setdefault(key,[]).append(f'{tag}/{limit}/{j+1}')
    for band,q in a.groupby(np.floor(-a.lat).astype(int)):
        for tag in POLICIES[:2]:
            for j,key in enumerate(spread(q,tag,5)):
                picks.setdefault(key,[]).append(f'{tag}/S{band}/{j+1}')
    p=a[a.key.isin(picks)].copy()
    p['selection']=[' '.join(picks[k])for k in p.key]
    return p.sort_values(['wide_field','robust_field','key'],ascending=False).reset_index(drop=True)
def summarize(t):
    out=[]
    for (group,limit),q in [((g,l),t[(t.group==g)&(t.limit<l)]) for g in ['study','control']for l in [10,15,20,25]]:
        a=q[q.valid]
        for metric in POLICIES+['box_full_pct','blur_full_pct','box_full_env_pct','wide_full_pct']:
            u=a[metric]
            out.append(dict(group=group,limit_nm=limit,metric=metric,n=len(q),valid=len(a),positive=(u>0).sum(),
                            ge_1pct=(u>=1).sum(),ge_5pct=(u>=5).sum(),ge_10pct=(u>=10).sum(),
                            median=u.median(),mean=u.mean(),p95=u.quantile(.95),maximum=u.max()))
    return pd.DataFrame(out)
def context(s):
    # Only reuse the costly native display and external data, not earlier rankings.
    todo=s[[not(HERE/(k+'.json')).exists() for k in s.key]]
    print('selected',len(s),'new',len(todo),flush=True)
    if len(todo):
        layers=open_all()
        for i in range(0,len(todo),10):
            x=shortlist.context(todo.iloc[i:i+10][['key','lon','lat','layer']])
            for r in x.to_dict('records'):
                key,lon,lat,bit=[r.pop(k) for k in ('key','lon','lat','layer')]
                u=support.measure(lon,lat,layers)
                name={1:'tow',2:'gp',4:'dhj'}[bit]
                r.update(u,source=name,margin_m=min(u[g+'_nearest'] for g in KEYS if g!=name),missing_m=u[name+'_missing'])
                (HERE/(key+'.json')).write_text(json.dumps(r,sort_keys=True,default=lambda v:v.item()))
            print('processed',min(i+10,len(todo)),flush=True)
        for f in layers.values():f.close()
    a=pd.concat((s,pd.DataFrame([json.loads((HERE/(k+'.json')).read_text())for k in s.key])),axis=1)
    a['either_nm']=a[['ga_nm','ref_nm']].abs().max(axis=1)
    a['native']=((a.margin_m>=1000)&(a.missing_m>=250))
    a['later']=((a.oi18_km>5)&(a.ship_km>5))
    a['screen']=a.native&a.later&(a.either_nm<25)
    a['angle']=np.rad2deg(gc()[a.row,3])
    # Instantaneous timing residual if directly at this coordinate at 40 kft, not a flight model.
    a['bto_us']=timing(a[['lon','lat']].to_numpy())
    return a
def finalists(a):
    picks={}
    for l in [10,15,20,25]:
        for m in POLICIES:
            z=a[a.screen&(a.either_nm<l)]
            for j,k in enumerate(spread(z,m,2)):
                picks.setdefault(k,[]).append(f'{m}/{l}/{j+1}')
    for m in POLICIES:
        for k in spread(a,m,2):
            picks.setdefault(k,[]).append(f'unfiltered/{m}')
    s=a[a.key.isin(picks)].copy()
    s['retained']=[' '.join(picks[k])for k in s.key]
    return s
def main(partial=False):
    t=read(partial)
    out=D if partial else R
    print('Read',len(t),flush=True)
    stats=summarize(t)
    stats.to_csv(out/'atlas_summary.csv',index=False,float_format='%.7f')
    s=select(t)
    a=context(s)
    b=finalists(a)
    for key,val in [('atlas',a),('short',b)]:val.to_csv(out/(key+'.csv'),index=False,float_format='%.7f')
    print(a.groupby(['layer','native','later']).size())
    print(b[['key','lon','lat','ga_nm','ref_nm','ship_km','margin_m','missing_m','box_full_pct',*POLICIES,'screen']].round(3).to_string(index=False))
if __name__=='__main__':main('--partial' in sys.argv)

"""Post-selection checks. Account for all southern locations passing both regional tests."""
from . import atlas,precise
from .terrain_grid import R,dem,gc
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
def main():
    t=atlas.read()
    t=t[t.valid&(t.layer==1)&(t.group=='study')].copy()
    t['joint']=t[['wide_raise','two_views']].min(axis=1)
    q=t[t.joint>=.25].sort_values('joint',ascending=False)
    print('candidate deep tow',len(t),'both >=.25',len(q),flush=True)
    a=atlas.context(q.reset_index(drop=True))
    z=dem();r=gc();f=precise.analytic()
    def recalc(row):
        trials=[]
        for rep in [311,312,313,314]:
            trials.extend(precise.assess(f,z,r,row,rep=rep))
        w=pd.DataFrame(trials).groupby('case').sum(numeric_only=True)
        b=w.loc['box'];d=w.loc['blur'];u=w.loc['wide']
        primary=min(b.full/b.n,b.high/b.n,b.envelope/b.n,d.full/d.n)
        wide=min(primary,d.envelope/d.n,u.high/u.n,u.envelope/u.n)*100
        cross=b.both/b.n*100
        return [row.key,wide,cross,min(wide,cross)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        out=list(pool.map(recalc,a.itertuples()))
    x=pd.DataFrame(out,columns=['key','fresh_wide','fresh_cross','fresh_joint'])
    t=a['key lon lat ga_nm ref_nm ship_km oi18_km margin_m missing_m wide_raise two_views joint screen'.split()].merge(x,on='key')
    print(t[t.screen][['key','joint','fresh_joint','ship_km','ga_nm','ref_nm']].round(3).to_string(index=False))
    v=[]
    for lim in [.25,.35,.4,.45,.5,.55,.6,.65,.75,1.0]:
        h=t[t.joint>=lim]
        for margin in [500,750,1000,1250]:
            for ship in [2,5,10,20]:
                y=h[(h.margin_m>=margin)&(h.missing_m>=250)&(h.ship_km>ship)&(h.oi18_km>ship)&(h.ga_nm.abs()<25)&(h.ref_nm.abs()<25)]
                y2=y[y.fresh_joint>=lim]
                v.append(dict(cutoff_pct=lim,product_m=margin,later_km=ship,initial=len(h),after=len(y),both_rounds=len(y2),keys=' '.join(y2.key)))
    df=pd.DataFrame(v)
    print(df[(df.product_m==1000)&(df.later_km==5)].to_string(index=False))
    df.to_csv(R/'joint_limits.csv',index=False)
    t.to_csv(R/'joint.csv',index=False,float_format='%.7f')
if __name__=='__main__':main()

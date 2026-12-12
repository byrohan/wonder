"""Measure every site crossing explicit multi-case thresholds, without spatial thinning."""
from . import gp_rank,atlas
import sys,pandas as pd,numpy as np
def reps(partial):
    gp=gp_rank.derive(gp_rank.load(partial))
    gp=gp[gp.valid&gp.bounded]
    reg=atlas.read(partial);reg=reg[reg.valid]
    # The same point may occur in multiple lists.
    groups=[('plan_positive',gp,'compact',1.e-8),('plan_shift',gp,'s150_full_pct',1.),
        ('plan_consistent',gp,'consistent',1.),('wide_raise',reg,'wide_raise',.5),('two_views',reg,'two_views',.5)]
    rows=[]
    for label,b,name,lim in groups:
        take=b.loc[b[name]>=lim,['key','lon','lat','row','col','layer','group',name]].copy()
        take['test']=label;take['threshold_pct']=0 if lim<1.e-7 else lim
        take=take.rename(columns={name:'score_pct'})
        rows.append(take)
    return pd.concat(rows).reset_index(drop=True)
def main(partial):
    t=reps(partial)
    d=atlas.D if partial else atlas.R
    m=atlas.context(t.drop_duplicates('key').reset_index(drop=True))
    cols='key source ga_nm ref_nm margin_m missing_m ship_km oi18_km screen ship ship_start_utc block'.split()
    z=t.merge(m[cols],on='key',validate='many_to_one')
    z['pass_arc']=z[['ga_nm','ref_nm']].abs().max(axis=1)<25
    z['pass_other']=z.margin_m>=1000
    z['pass_blank']=z.missing_m>=250
    z['pass_ship']=z.ship_km>5
    z['pass_trace']=z.oi18_km>5
    order=['pass_arc','pass_other','pass_blank','pass_ship','pass_trace']
    assert np.all(z[order].all(axis=1)==z.screen)
    rows=[]
    for (g,k),a in z.groupby(['group','test']):
        left=a
        row=dict(group=g,test=k,threshold_pct=a.threshold_pct.iloc[0],all_centres=len(a))
        for c in order:
            left=left[left[c]]
            row[c]=len(left)
        for r in [0,2,5,10,20]:
            row[f'both_later_{r}km']=len(a[a.pass_arc&a.pass_other&a.pass_blank&(a.ship_km>r)&(a.oi18_km>r)])
        rows.append(row)
    tab=pd.DataFrame(rows);tab.to_csv(d/'threshold_summary.csv',index=False)
    z.sort_values(['test','group','score_pct'],ascending=[True,False,False]).to_csv(d/'thresholds.csv',float_format='%.7f',index=False)
    print(tab.to_string(index=False))
    print('all',len(m),'retained',z[z.screen].key.nunique())
    print(z[z.screen][['key','lon','lat','source','test','score_pct','ga_nm','ref_nm','ship_km','oi18_km']].sort_values('score_pct',ascending=False).round(4).head(24).to_string(index=False))
if __name__=='__main__':main('--partial'in sys.argv)

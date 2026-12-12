"""Rebuild the passage tables or independently audit them without forcing data."""
from argparse import ArgumentParser
import numpy as np
import pandas as pd
from sources import DATA,OUT
from season import CACHE,CONFIG,SIZE,BATCHES
from passage import EXACT,LAT,LABELS,PARAM,YEARS

MAIN='r200_entry400'
FOCAL=['left10','left20','left10z0','left20z0']
SCORE=['r50_entry400','r100_entry400',MAIN,'r300_entry400','r200_ever',
       'r200_late','r200_entry450','r200_entry478','complete','active400']
KEY=['config','model','year']
SUB=KEY+['strip']

def check(df):
    assert np.all(df.complete+df.exit_box+df.masked==df.n)
    assert (df.complete<=df.active400).all()
    assert (df.west_16_26<=df.west60).all()
    cols=[f'day{i}' for i in range(0,500,50)]
    assert (df[cols].sum(axis=1)==df.r200_ever).all()
    assert (df.day400+df.day450==df.r200_entry400).all()
    assert (df.day450==df.r200_entry450).all()
    for r in [50,100,200,300]:
        a=df.filter(regex='^r'+str(r)+'_').rename(columns=lambda v:v.split('_')[-1])
        for group in (['ever','late','entry400','entry450','entry478'],['late','late450','late478','entry478']):
            assert (np.diff(a[group].values,axis=1)<=0).all()
        assert (a.entry450<=a.late450).all()
    for tag in ['ever','late']:
        assert (np.diff(df[[f'r{r}_{tag}' for r in [50,100,200,300]]],axis=1)>=0).all()
    assert (df.groupby(KEY).strip.nunique()==len(LABELS)).all()
    assert (df.groupby(KEY).n.nunique()==1).all()
    assert set(df.strip)==set(LABELS)
    assert np.all(df.select_dtypes(include='number')>=0)

def cases(name):
    if name=='reference':
        return [('reference',m,2014,i,DATA/'reference_batches'/f'{m}_{i}.csv') for m in FOCAL for i in range(BATCHES)]
    cfgs=['base'] if name=='base' else sorted(set(CONFIG)-{'base'})
    return [(c,m,y,i,CACHE/f'{c}_{m}_{y}_{i}.csv') for c in cfgs
            for m in (sorted(PARAM) if c=='base' else FOCAL[:2]) for y in YEARS
            for i in range(BATCHES if c=='base' else 4)]

def gather(name):
    parts=[]
    for c,m,y,i,path in cases(name):
        f=pd.read_csv(path)
        assert f.strip.tolist()==LABELS and (f.n==SIZE).all()
        assert (f.config==c).all() and (f.model==m).all() and (f.year==y).all() and (f.batch==i).all()
        parts.append(f)
    h=pd.concat(parts,ignore_index=True)
    check(h)
    big=h.drop(columns='batch').groupby(SUB,as_index=False).sum(numeric_only=True)
    small=h.loc[h.strip.isin(EXACT),SUB+['batch','n']+SCORE]
    big.to_csv(OUT/f'passage_{name}.csv',index=False)
    small.to_csv(OUT/f'fixed_{name}.csv',index=False)

def read(name):
    df=pd.read_csv(OUT/f'passage_{name}.csv')
    fixed=pd.read_csv(OUT/f'fixed_{name}.csv')
    assert not df.duplicated(SUB).any() and not fixed.duplicated(SUB+['batch']).any()
    check(df)
    combos=cases(name)
    assert set(map(tuple,fixed[KEY+['batch']].values))=={case[:4] for case in combos}
    assert len(fixed)==len(combos)*len(EXACT)
    assert df.n.sum()==len(combos)*SIZE*len(LABELS) and (fixed.n==SIZE).all()
    assert (df.n==(BATCHES if name!='stress' else 4)*SIZE).all()
    pd.testing.assert_frame_equal(df[df.strip.isin(EXACT)].set_index(SUB).sort_index()[['n']+SCORE],
                                 fixed.drop(columns='batch').groupby(SUB).sum())
    print(name,'simulated paths',int(df.n.sum()))
    return df,fixed

def pairs(fixed):
    out=[]
    for key,g in fixed.groupby(KEY):
        for metric in SCORE:
            q=g.pivot(index='batch',columns='strip',values=metric)/SIZE*100
            delta=q.north-q.south
            out.append(dict(zip(KEY,key),metric=metric,batches=len(delta),
                north_pct=q.north.mean(),south_pct=q.south.mean(),delta_pp=delta.mean(),
                mc_se_pp=delta.std(ddof=1)/np.sqrt(len(q)),positive_batches=int((delta>0).sum())))
    return pd.DataFrame(out)

def profiles(df):
    out=[]
    for (config,model),g in df.groupby(['config','model']):
        f=g[g.strip.str.endswith('S')].pivot(index='strip',columns='year',values=MAIN)
        n=g.n.iloc[0]
        assert len(f)==len(LAT)
        for year in f:
            order=f[year].sort_values(ascending=False,kind='stable')
            others=f.drop(columns=year).mean(axis=1)
            peak=order.index[0]
            out.append(dict(config=config,model=model,year=year,peak=peak,peak_pct=100*order.iloc[0]/n,
                median_pct=100*order.median()/n,peak_control_pct=100*others.loc[peak]/n,
                peak_shift_pp=100*(order.iloc[0]-others.loc[peak])/n,
                strips_beating_controls=int((f[year]>f.drop(columns=year).max(axis=1)).sum()) if len(f.columns)>1 else np.nan,
                at_least_half_peak=int((order>=order.iloc[0]*.5).sum()) if order.iloc[0]>0 else 0))
    return pd.DataFrame(out)

def chart(df,compare):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
                         'text.color':'#172f45','xtick.color':'#445a6b','ytick.color':'#445a6b',
                         'axes.titlecolor':'#172f45','axes.labelcolor':'#445a6b'})
    fig,axes=plt.subplots(2,2,figsize=(12,8),gridspec_kw=dict(height_ratios=[1.42,1]))
    fig.subplots_adjust(left=.083,right=.965,bottom=.143,top=.812,hspace=.53,wspace=.17)
    palette=['#075e75','#c96727','#628877']
    fig.text(.043,.939,'The drift comparison depends on how wind is counted',size=19,weight='bold')
    fig.text(.044,.893,'First passage within 200 km of Réunion on days 400–508  •  March 2014 starts  •  16,384 simulated paths per point',size=11)
    for j,angle in enumerate([10,20]):
        model='left'+str(angle)
        a,b=axes[:,j]
        a.set_title(f'{angle}° left of downwind',loc='left',weight='bold',size=13,pad=11)
        q=df[(df.year==2014)&df.strip.str.endswith('S')&(df.config=='base')]
        for k,m in enumerate([model,model+'z0']):
            t=q[q.model==m].set_index('strip').loc[LABELS[:-3]]
            a.plot(LAT,t[MAIN]*100/t.n,color=palette[k],lw=2.1,label=['15 m','Surface'][k])
        a.set(xlim=(28,40),ylim=(0,18),yticks=[0,4,8,12,16])
        a.yaxis.set_major_formatter(PercentFormatter(xmax=100,decimals=0))
        a.set_xlabel('Arc strip centre (°S)')
        a.legend(loc='upper left',ncol=2,frameon=False)
        a.grid(axis='y',color='#e0e7eb')
        t=compare[(compare.year==2014)&(compare.metric==MAIN)]
        sets=[('base',model,'15 m'),('base',model+'z0','Surface')]
        if (t.config=='reference').any():
            sets.extend([('reference',model,'15 m adjusted'),('reference',model+'z0','Surface adjusted')])
        b.set_title('Fixed starts  ·  north minus south',loc='left',size=11,weight='bold',pad=8)
        for i,(c,m,label) in enumerate(sets):
            row=t[(t.config==c)&(t.model==m)].iloc[0]
            v=row.delta_pp
            color=palette[i%2]
            b.barh(i,v,color=color,height=.55,alpha=1 if i<2 else .65)
            b.errorbar(v,i,xerr=2*row.mc_se_pp,fmt='none',ecolor='#213649',capsize=3)
            b.text(-8.9,i,label,va='center',fontsize=9)
            b.text(v+np.sign(v)*.59,i,f'{v:+.2f}',va='center',ha='left' if v>0 else 'right',fontsize=9,weight='bold')
        b.axvline(0,lw=1,color='#455965')
        b.set(xlim=(-9.1,10),ylim=(len(sets)-.4,-.6),yticks=[],xticks=[-4,0,4,8])
        b.set_xlabel('Difference in percentage points')
        for ax in [a,b]:
            ax.tick_params(length=0,pad=5)
    fig.text(.044,.052,'Top curves use strips with ±20 NM offsets. Bottom bars use two exact sonar-map coordinates. Whiskers show ±2 simulation SE only.',size=9)
    fig.text(.044,.026,'These circles include open water. No beaching, reporting or aircraft-location probabilities can be inferred.',size=9,weight='bold')
    fig.savefig(OUT/'passage.png',dpi=180)
    plt.close(fig)

def main():
    p=ArgumentParser()
    p.add_argument('--audit',action='store_true')
    p.add_argument('--reference',action='store_true')
    args=p.parse_args()
    names=['base','stress']+(['reference'] if args.reference else [])
    if not args.audit:
        for x in names: gather(x)
    a,b=zip(*(read(x) for x in names))
    totals=pd.concat(a,ignore_index=True)
    p=pairs(pd.concat(b,ignore_index=True))
    q=profiles(totals)
    for obj,name in [(p,'contrasts'),(q,'peaks')]:
        dest=OUT/f'passage_{name}.csv'
        if args.audit:
            saved=pd.read_csv(dest)
            saved=saved[saved.config.isin(totals.config.unique())].reset_index(drop=True)
            pd.testing.assert_frame_equal(saved,obj,check_dtype=False,atol=.000001,rtol=0.)
        else:
            obj.to_csv(dest,index=False,float_format='%.7f')
    if not args.audit:
        chart(totals,p)
    print(p[(p.year==2014)&(p.metric==MAIN)&p.model.isin(FOCAL)].round(3).to_string(index=False))
    print(q[(q.year==2014)&q.model.isin(FOCAL)].round(3).to_string(index=False))

if __name__=='__main__':
    main()

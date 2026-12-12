"""Check Q13 and four reference locations, and split the regional GP comparison by track."""
from .shading import *
from .terrain_grid import geo
from .gp_trials import posline
from .zgrid import ll
from shapely import contains_xy
from shapely.geometry import shape
from matplotlib import pyplot as plt
def run():
    z=tests();u=z['u'];v=z['v']
    ft=json.load(open(R/'gp_query.geojson'))['features'][0]
    t=ft['properties'];q=shape(ft['geometry'])
    uc,vc=z2([t['lon']],[t['lat']])
    rows=[]
    for key,lon,lat in [('Q13',t['lon'],t['lat']),('N',94.4541,-33.8739)]+[
          ('V%04d-%05d'%(i,j),*geo(i,j))for i,j in [(2545,9945),(3332,9522),(3398,9397)]]:
        a,b=z2([lon],[lat])
        ii=np.where(np.abs(u-a)<(4600 if key=='Q13'else 100))[0]
        jj=np.where(np.abs(v-b)<(160 if key=='Q13'else 100))[0]
        i,j=np.meshgrid(ii,jj,indexing='ij')
        if key=='Q13':
            ok=contains_xy(q,*ll(u[i],v[j]));i=i[ok];j=j[ok]
        else:i=i.ravel();j=j.ravel()
        for off in (range(-20,6) if key=='Q13'else [0]):
            k=j+32*off
            if k.min()<0 or k.max()>=len(v):continue
            pred=z['s0'][i,k]
            qq=(z['count'][i,k]==10)&np.isfinite(pred)
            rows.append(dict(key=key,offset_lines=off,tiles=len(i),present=qq.sum(),
                    obstructed=(pred>150).sum(),valid=np.isfinite(pred).sum(),peak_m=np.nanmax(pred),
                    obstructed_present=(pred[qq]>150).sum(),median=np.median(z['tone'][i[qq],k[qq]]) if qq.any()else np.nan,
                    spread=np.median(z['std'][i[qq],k[qq]]) if qq.any()else np.nan))
    df=pd.DataFrame(rows);df.to_csv(R/'shade_cases.csv',index=False,float_format='%.5f')
    print(df.round(2).to_string(index=False))
    # Pair blocked and clear samples at exactly the same V within 10 km, keeping
    # signed slopes. Remove one line at a time as a stability check.
    base=(z['count']==10)&np.isfinite(z['slope'])&np.isfinite(z['strike'])
    for k in range(-700,801,100):base&=np.isfinite(z['s%d'%k])&(z['s%d'%k]<1.e5)
    base&=(abs((z['v'][None,:]+800)%1600-800)>=200)
    i,j=np.where(base)
    blocks=(i//200)*len(v)+j
    p=z['slope'][i,j];q=z['strike'][i,j];tone=z['tone'][i,j];h=z['s0'][i,j]
    line=np.rint(v[j]/1600).astype(int)
    out=[]
    for s in [1,.75,.5,.25]:
        # Same-sign cross slope, absolute along slope. Vary bin resolution.
        key=(blocks.astype('int64')*1000+np.floor(p/(s*.05)).clip(-490,490).astype(int))*500+np.floor(abs(q)/(s*.08)).clip(0,499).astype(int)
        key=pd.factorize(key)[0]
        for alt in [150,200]:
            a=h>alt
            n=np.bincount(key[~a],minlength=key.max()+1)
            y=np.bincount(key[~a],weights=tone[~a],minlength=len(n))/np.maximum(1,n)
            for min_n in [1,5]:
                select=a&(n[key]>=min_n)
                delta=tone[select]-y[key[select]]
                ids=line[select]
                diffs=[np.mean(delta[ids!=x])for x in np.unique(ids)]
                out.append(dict(scale=s,altitude=alt,min_clear=min_n,total=a.sum(),paired=len(delta),
                    mean=delta.mean(),median=np.median(delta),lines=len(diffs),loo_low=min(diffs),loo_high=max(diffs)))
    dd=pd.DataFrame(out);dd.to_csv(R/'shade_robust.csv',index=False,float_format='%.5f')
    print(dd.round(2).to_string(index=False))
def plot():
    d=pd.read_csv(R/'shading.csv')
    fig,ax=plt.subplots(1,2,figsize=(10.7,3.2),layout='constrained',sharey=True)
    for axis,h in zip(ax,[150,200]):
        axis.axhline(0,color='#98b5bb',lw=1)
        axis.axvline(0,color='#a4b7bd',ls=':',lw=1)
        for m,title,c in [('location','Location alone','#216579'),('signed','Similar slopes','#c55723')]:
            z=d[(d.altitude==h)&(d.match==m)]
            axis.plot(z.shift_m,z.tone_delta,'o-',ms=4,lw=2,label=title,color=c)
        axis.set_title(f'Assumed height of {h} m above the bed',fontsize=12,color='#103545',loc='left')
        axis.spines[['top','right','left']].set_visible(False)
        axis.grid(axis='y',color='#d6e4e8',lw=.5)
        axis.set_xticks([-600,-300,0,300,600,800])
        axis.tick_params(length=0,pad=5,labelsize=10)
        axis.set_xlabel('Shift of the whole grid (m toward NW)',fontsize=10)
        axis.set_ylim(-24,44);axis.legend(loc='upper left',fontsize=9,frameon=False,ncol=2)
    ax[0].set_ylabel('Image value difference from clear views',fontsize=10)
    fig.savefig(R/'shade_check.png',dpi=200)
if __name__=='__main__':run();plot()

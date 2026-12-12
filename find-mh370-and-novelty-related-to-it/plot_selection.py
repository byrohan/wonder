"""Chart and independent re-weighting of the saved 50 km encounter matrix."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from sources import OUT
from objects import objects

def audit(d):
    # Recompute directly from the CSV, without using the control generator.
    m=pd.read_csv(OUT/'mean_scores50.csv')
    a=objects()
    assert list(m.columns)==[f's{s}_p{p}' for s,p in zip(a['scene'],a['point'])]
    g=a['kind']==5
    top=m.iloc[:,g].mean(axis=1)
    means=np.stack([m.iloc[:,a['scene']==i].mean(axis=1) for i in [1,2,3,4]])
    matched=np.average(means,weights=np.bincount(a['scene'][g])[1:],axis=0)
    for obs,key in [(top,'top'),(matched,'matched'),(m.mean(axis=1),'all_detections'),(means.mean(axis=0),'equal_scenes')]:
        np.testing.assert_allclose(obs,d[key],rtol=1e-6,atol=1e-15)
        print(key,'TV versus top',np.abs(top/top.sum()-obs/obs.sum()).sum()/2)

def chart():
    d=pd.read_csv(OUT/'profiles.csv').query('width_km==50').reset_index(drop=True)
    audit(d)
    grouped=d.groupby('along_km')
    lat=d.loc[d.cross_nm==0,'lat'].abs().to_numpy()
    shades=['#153e63','#d65437','#098077','#a08a4b']
    labels=['12 highest-rated objects','Same image counts, all objects','Equal weight per image','All 70 equally weighted']
    keys=['top','matched','equal_scenes','all_detections']
    fig=plt.figure(figsize=(10.3,6.3),facecolor='#f9faf7')
    gs=fig.add_gridspec(2,1,height_ratios=[3,1],top=.78,bottom=.22,left=.11,right=.96,hspace=.22)
    ax,sub=[fig.add_subplot(g,facecolor='#f9faf7') for g in gs]
    for x in [ax,sub]:
        x.spines[:].set_visible(False)
        x.grid(axis='y',color='#d9e0df',lw=.7)
        x.tick_params(length=0,pad=6,colors='#365058')
        x.set_xlim(38.5,32.5)
        x.xaxis.set_major_locator(MultipleLocator(1))
    for i,(key,label,color) in enumerate(zip(keys,labels,shades)):
        v=grouped[key].sum().values/d[key].sum()*100
        if i==0:
            base=v
        if i==1:
            sub.axhline(0,color='#74909a',lw=.8)
            sub.fill_between(lat,0,base-v,color=color,alpha=.88)
        ax.plot(lat,v,color=color,label=label,lw=[3.1,2,1.7,1.7][i],ls=['-','--','-',':'][i],zorder=[3,4,2,1][i])
    ax.set_ylim(bottom=0)
    ax.tick_params(labelbottom=False)
    ax.legend(frameon=False,loc='upper right',fontsize=9,handlelength=3)
    ax.set_ylabel('Score share per 10 km (%)',fontsize=10,color='#365058')
    sub.set_ylabel('Top − matched\n(pct. points)',fontsize=9,color='#365058')
    sub.set_xlabel('Latitude of the arc centreline (°S)',color='#365058',labelpad=9)
    fig.text(.055,.9,'What do the object ratings add?',fontsize=21,fontweight='bold',color='#153e63')
    fig.text(.055,.838,'The 12 highest-rated points and their image-matched control give nearly the same profile.',fontsize=11,color='#365058')
    fig.text(.055,.065,'Conditional drift scores only. Five cross-arc offsets summed per 10 km step.\n50 km kernel • Eight surface scenarios • 8–23 March 2014 • GA Record 2017/13 and Copernicus Marine',color='#365058',fontsize=9,linespacing=1.45)
    fig.savefig(OUT/'conditional.png',dpi=165)
    plt.close(fig)

if __name__=='__main__':
    chart()

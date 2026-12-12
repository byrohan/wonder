"""Two counterfactual views of one location on the deep-tow survey."""
from .tow_texture import *
from matplotlib import pyplot as plt
from scipy.ndimage import map_coordinates
from .alternatives import SITES
import numpy as np
def section(key,se):
    i,j=map(int,key[1:].split('-'))
    lon,lat=geo(i,j)
    az=gc()[i,3]
    sx=np.cos(az);sy=-np.sin(az)
    proj=local(lon,lat)
    x=np.sort(np.r_[np.arange(-1100.,1101.),se,se+850])
    ll=proj.transform(x*sx,x*sy,direction='INVERSE')
    z=map_coordinates(dem(),pix(*ll),order=1,output=float)
    h=z[x==0][0]+1
    rows=[]
    for d in [se,se+850]:
        i=x/d
        ok=(i>=0)&(i<=1)
        y=z[x==d][0]+150
        ray=h+(y-h)*i
        t=ok&(i>0)
        need=((z[t]-h)/i[t]).max()+h-(y-150)
        rows.append(dict(key=key,lon=lon,lat=lat,az=np.rad2deg(az),depth=1-h,dist=d,sonar_z=y,
                     obstruction=(z-ray)[ok].max(),needed_m=need))
    return x,z,rows
def main(partial):
    root=D if partial else R
    out=[]
    d=pd.read_csv(root/'tow_texture.csv').set_index('key')
    for key in SITES:
        se=d.loc[key,'plan']
        x,z,rows=section(key,se)
        out.extend(rows)
        if key!=SITES[0]:continue
        a=np.load(TILES/(key+'.npy'))
        fig,(ax,b)=plt.subplots(1,2,figsize=(10.7,3.85),width_ratios=(1,1.42),layout='constrained')
        ax.imshow(a[440:760,360:840],cmap='gray',vmin=0,vmax=255,extent=[-1200,1200,-800,800],aspect='equal')
        ax.set_title('Public deep-tow image',fontsize=12,loc='left',color='#0d3546',weight='bold')
        ax.axhline(0,color='#ffd54e',lw=1.5)
        ax.scatter([0],[0],s=80,facecolor='none',edgecolor='#a14200',lw=2,zorder=6)
        ax.set_ylabel('Along survey toward NE (m)')
        for axis in (ax,b):
            axis.tick_params(length=0,pad=6,labelsize=9)
            axis.spines[['top','right','left']].set_visible(False)
            axis.set_xlabel('Distance across survey toward SE (m)',fontsize=10)
        b.set_title('Two possible views of the same point',fontsize=12,loc='left',color='#0d3546',weight='bold')
        b.fill_between(x,z.min()-20,z,color='#d7e5e5')
        b.plot(x,z,color='#366273',lw=2)
        b.set_ylim(z.min()-30,max(z.max(),max(r['sonar_z']for r in rows))+130)
        b.set_xlim(-1080,1080);b.set_ylabel('Elevation (m)',fontsize=10)
        b.grid(axis='y',lw=.4,color='#b5c7cb')
        for r,tone,txt in zip(rows,['#b64916','#006e62'],['Inferred 17NW','Other side']):
            x0=r['dist'];h=r['sonar_z']
            ax.axvline(x0,color=tone,lw=2,ls='--')
            b.plot([x0,0],[h,1-r['depth']],color=tone,lw=2.4)
            b.scatter([x0],[h],marker='v',s=65,color=tone)
            b.annotate(txt,(x0,h),xytext=(0,12),textcoords='offset points',ha='center',color=tone,fontsize=10,weight='bold')
        b.scatter(0,1-rows[0]['depth'],s=48,color='#163c4c',zorder=6)
        fig.savefig(root/'ridge_view.png',dpi=190)
        fig.savefig(D/'ridge_sm.png',dpi=85)
    z=pd.DataFrame(out);z.to_csv(root/'tow_rays.csv',index=False,float_format='%.7f');print(z.round(3).to_string(index=False))
if __name__=='__main__':main('--partial'in sys.argv)

"""Movie S1 -> map tracks, alternative graticule fits, NOAA temperature validation."""
from itertools import permutations
from datetime import date,timedelta
from scipy.interpolate import RegularGridInterpolator
import numpy as np
from movie import decode,pick,ticks,COLORS
from lepas import pack
from evidence import export,dist
from s4 import traces
from forcing import F
from atmos import clip
from evidence import R
from pyproj import Geod
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

G=Geod(ellps='WGS84')
def getmarkers():
    area,idx=decode()
    # Include both interval boundaries to test within-day motion and compression.
    out=np.empty((3,155,5,3))
    for h in range(3):
        for day,(l,r) in enumerate(zip(idx,idx[1:])):
            j=[(l+r)//2,l,r-1][h]
            for c,(_,score,x,y,_,_) in enumerate(pick(area[j])):
                out[h,day,c]=[x,y,score]
    return out,idx

def degrees(a,threshold=.35,dx=0,dy=0):
    (sx,bx),(sy,by)=ticks()
    p=np.stack([(a[:,:,0]+dx-bx)/sx,(a[:,:,1]+dy-by)/sy],axis=-1)
    p[a[:,:,2]<threshold]=np.nan
    return p

def ocean():
    clip('sst',2015)
    with np.load(F/'sst2015.npz') as f:
        # Date, not a conversion between UTC instants and analysis-centre times.
        assert f['t'][55]==np.datetime64('2015-02-25') and f['t'][209]==np.datetime64('2015-07-29')
        return RegularGridInterpolator((np.arange(-2,157),f['y'],f['x']),f['v'][53:212],bounds_error=False,fill_value=np.nan)

def compare(p,T,sst,dt=0):
    z=sst((np.arange(155)[:,None]+dt,p[:,:,1],p[:,:,0]))
    err=z[:,:,None]-T[:,None,:]
    return np.sqrt(np.nanmean(err**2,axis=0)),np.isfinite(err).sum(0),z

def match(p,i,a):
    ok=np.isfinite(p[:,0])
    x=p[ok]
    # A chord on the WGS84 ellipsoid cannot exceed the surface geodesic.
    # Prune only if the RMS chord is already greater than the best known RMS.
    def ecef(b):
        u,v=np.radians(b.astype(float)).T
        e=G.es
        n=6378.137/np.sqrt(1-e*np.sin(v)**2)
        return np.stack([n*np.cos(v)*np.cos(u),n*np.cos(v)*np.sin(u),n*(1-e)*np.sin(v)],axis=-1)
    X=ecef(x)
    lower=[]
    for start in range(0,len(a),1000):
        chunk=a[start:start+1000][:,ok,:2]
        diff=ecef(chunk.reshape(-1,2)).reshape(len(chunk),-1,3)-X
        lower.extend(np.sqrt(np.mean(np.sum(diff**2,axis=2),axis=1)))
    def true(j):
        v=a[j,ok,:2].astype(float)
        r=G.inv(*x.T,*v.T)[2]/1e3
        return np.sqrt(np.mean(r*r))
    order=np.argsort(lower)
    upper=true(order[0])
    best,k=min((true(j),int(j)) for j in order if lower[j]<upper+1.e-6)
    return k+1,best,true(i-1)

def evaluate():
    raw,idx=getmarkers()
    sst=ocean()
    traces_by_id=traces()
    ids=[i for i,c in COLORS.values()]
    T=np.stack([traces_by_id[j] for j in ids],axis=1)
    p=degrees(raw[0])
    m,n,z=compare(p,T,sst)
    export('movie_sst',[dict(colour=k,id=ids[i],curve=ids[j],days=n[i,j],rms_C=round(m[i,j],5))
                        for i,k in enumerate(COLORS) for j in range(5)])
    print('errors',m.round(3),'counts',n.diagonal())
    variants=[]
    perms=list(permutations(range(5)))
    for h in range(3):
        for thr in (.35,.50):
            for dx,dy in [(0,0),(-1,-1),(-1,1),(1,-1),(1,1),(-2,-2),(-2,2),(2,-2),(2,2)]:
                for dt in (0,-1,1):
                    v=degrees(raw[h],thr,dx,dy)
                    e,c,b=compare(v,T,sst,dt)
                    sums=np.array([e[np.arange(5),k].mean() for k in perms])
                    common=np.isfinite(T).all(axis=1)
                    common_sum=np.sqrt(np.nanmean((b[common,:,None]-T[common,None,:])**2,axis=0))
                    cs=np.array([common_sum[np.arange(5),k].mean()for k in perms])
                    variants.append(dict(frame=['middle','first','last'][h],threshold=thr,dx=dx,dy=dy,days_shift=dt,
                        min_days=int(c.diagonal().min()),matches=int(np.sum(e.argmin(1)==np.arange(5))),
                        assignment_rank=1+int((sums<sums[0]).sum()),margin_C=round(sums[1:].min()-sums[0],5),
                        worst_rms_C=round(e.diagonal().max(),5),common_rank=1+int((cs<cs[0]).sum())))
    export('movie_variants',variants)
    print(len(variants),sum(v['matches']==5 for v in variants),sum(v['assignment_rank']==1 for v in variants),
          sum(v['common_rank']==1 for v in variants),max(v['worst_rms_C'] for v in variants))
    particles=pack('Feb25')[:,::2]
    summary=[]
    rows=[]
    for i,k in enumerate(COLORS):
        xy=p[:,i]
        ds=dist(xy)
        ok=np.flatnonzero(np.isfinite(ds))
        j=np.nanargmin(ds)
        near,best,same=match(xy,ids[i],particles)
        row=dict(colour=k,id=ids[i],seen=len(ok),first=ok[0],last=ok[-1],closest_day=j,
             closest_date=str(date(2015,2,25)+timedelta(days=int(j))),closest_NE_km=round(ds[j],2),
             last_NE_km=round(ds[ok[-1]],2),max_E=round(np.nanmax(xy[:,0]),4),
             same_id_rms_km=round(same,2),best_id=near,best_rms_km=round(best,2))
        print(*row.values())
        summary.append(row)
        for t in ok:
            rows.append(dict(colour=k,id=ids[i],day=int(t),date=str(date(2015,2,25)+timedelta(days=int(t))),
              frame=(idx[t]+idx[t+1])//2,score=round(raw[0,t,i,2],4),lon=round(xy[t,0],4),
              lat=round(xy[t,1],4),NE_km=round(ds[t],2),oisst_C=round(z[t,i],4) if np.isfinite(z[t,i]) else ''))
    export('movie_positions',rows)
    export('movie_match',summary)
    plot(p,m,T,z)
def plot(p,m,T,z):
    labels=[str(i)for i,c in COLORS.values()]
    palette=['#bf392b','#155dac','#248348','#8a48ad','#c06a04']
    fig=plt.figure(figsize=(12,7),layout='constrained')
    gs=fig.add_gridspec(2,2,width_ratios=[1.3,1],height_ratios=[2.4,1])
    ax=fig.add_subplot(gs[0,0])
    mat=fig.add_subplot(gs[0,1])
    prof=fig.add_subplot(gs[1,:])
    fig.suptitle('Five simulated tracks recovered from the flaperon study',weight='bold',size=17)
    ax.set_title('Visible markers in Movie S1, February–July 2015',loc='left',pad=10,fontsize=11)
    for i,c in enumerate(palette):
        x,y=p[:,i].T
        ax.plot(x,y,'.-',ms=2.7,lw=1.35,color=c,label=labels[i])
        ax.plot(x[-1],y[-1],'o',color=c,ms=6,mec='white',mew=.7)
    ax.plot(55.65,-20.94,'*',color='#212817',ms=12)
    ax.text(56,-20.85,'Réunion',size=10)
    ax.legend(ncols=1,loc='lower left',fontsize=9,frameon=False)
    ax.set_xlabel('Longitude (°E)')
    ax.set_ylabel('Latitude (°S)')
    ax.set_yticks(np.arange(-32,-19,2),[str(i)for i in range(32,19,-2)])
    ax.grid(alpha=.2)
    ax.set_aspect(1.10)
    ax.set_xlim(51.4,72)
    ax.set_ylim(-32.6,-20)
    mat.set_title('Temperature mismatch, RMS (°C)',loc='left',pad=10,fontsize=11)
    cm=LinearSegmentedColormap.from_list('mismatch',['#e6f5f0','#95c9be','#287779','#093e54'])
    mat.imshow(m,cmap=cm,vmin=.2,vmax=2.2)
    mat.set_xticks(range(5),labels)
    mat.set_yticks(range(5),labels)
    mat.set_xlabel('Temperature curve in Figure S4')
    mat.set_ylabel('Track in Movie S1')
    for j in range(5):
        mat.get_yticklabels()[j].set_color(palette[j])
        for k in range(5):
            mat.text(k,j,f'{m[j,k]:.2f}',ha='center',va='center',fontsize=11,weight='bold' if j==k else 'normal',color='white'if m[j,k]>1.25 else '#14303e')
    prof.plot(T[:,1],'.',color='#303b43',ms=4,label='Figure S4, blue curve')
    prof.plot(z[:,1],color=palette[1],lw=1.6,label='NOAA OISST on recovered blue track')
    prof.set_xlim(0,154)
    prof.set_ylabel('Temperature (°C)')
    prof.set_xlabel('Days from 25 February 2015')
    prof.grid(alpha=.2)
    prof.legend(loc='upper right',frameon=False,fontsize=9)
    for a in (prof,mat,ax):a.spines[['top','right']].set_visible(False)
    fig.supxlabel('Dots at the end of each line mark July 29. Missing markers remain gaps. These simulated paths cover only the final months.\nSource  ·  Herbert 2023, USF, V4, CC BY-NC 3.0   /   Al-Qattan et al. 2023   /   NOAA OISST v2.1 via PSL',size=9,color='#43515a')
    fig.savefig(R/'movie.png',dpi=135)
if __name__=='__main__':evaluate()

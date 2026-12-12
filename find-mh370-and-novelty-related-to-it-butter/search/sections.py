"""Map image statistics perpendicular to the reference arc. No range labels here."""
from .stripes import *
from scipy.ndimage import uniform_filter1d,gaussian_filter1d
from matplotlib import pyplot as plt
import warnings
FEATURES=['mean','sigma','across','along','texture','ratio','sat','jump','coherence','dark']
X=np.arange(-3000,3000,5)+2.5
def stats(a):
    a=a.astype(np.float32)
    a[a<1]=np.nan
    # Microtexture differences between neighbouring locations. Average across rows of 50m length.
    b=a.reshape(120,10,-1)
    ok=np.isfinite(b).mean(1)
    diffx=np.abs(np.diff(a,axis=1,append=np.nan)).reshape(b.shape)
    diffy=np.abs(np.diff(a,axis=0,append=np.nan)).reshape(b.shape)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        mx=np.nanmean(diffx,1);my=np.nanmean(diffy,1)
        mean=np.nanmean(b,1);sd=np.nanstd(b,axis=1)
        dx=np.diff(a,axis=1,append=np.nan).reshape(b.shape)
        coherence=np.abs(np.nanmean(dx,1))/(mx+3)
        jump=np.abs(np.nanmean(dx,1))
        ft=np.array([mean,sd,mx,my,np.log(mx+my+3),np.log((mx+3)/(my+3)),np.nanmean((b>=246)|(b<=10),1),
                     jump,coherence,np.nanmean(b<30,1)])
    ft[:,ok<.8]=np.nan
    return ft
def sections(key):
    path=TILES/(key+'-profiles.npz')
    if not path.exists():
        a=np.load(TILES/(key+'.npy'))
        ft=stats(a)
        np.savez_compressed(path,v=ft.astype('float16'))
        return ft.astype('float16').astype(float)
    return np.load(path)['v'].astype(float)
def reducer(a):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        return np.nanmedian(a,axis=1)
def plot(keys):
    fig,axs=plt.subplots(len(keys),2,figsize=(12,len(keys)*2.1),layout='constrained')
    for ax,k in zip(axs,keys):
        a=np.load(TILES/(k+'.npy'));ft=sections(k)
        ax[0].imshow(a[400:800],cmap='gray',vmin=20,vmax=240,extent=[-3000,3000,-1000,1000],aspect='auto')
        ax[0].set_ylabel(k)
        t=reducer(ft[:,40:80])
        for j in [0,4,5,8]:
            u=t[j]
            ax[1].plot(X,gaussian_filter1d((u-np.nanmedian(u))/(np.nanstd(u)+1e-6),2),lw=.7,label=FEATURES[j])
        for a in ax:
            a.axvline(0,color='#f03e36',ls=':')
            a.set_xlim(-2500,2500)
            a.tick_params(labelsize=8)
    axs[0,1].legend(ncol=4,fontsize=7,loc='upper center')
    fig.savefig(D/('prof'+keys[0]+'.png'),dpi=100)
if __name__=='__main__':
    plot(sys.argv[1:]or ['C14','C15','C20','C25','C35'])

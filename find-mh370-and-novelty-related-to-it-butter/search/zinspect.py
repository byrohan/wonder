"""Profile each nominal cross-track bin, including the approximate R6 trace."""
from .zgrid import *
from quality_control import segments
from matplotlib import pyplot as plt
BINS=U.reshape(-1,40).mean(1)
def traces():
    for i,(x,y,u,v) in enumerate(segments):
        east,north=z2([x,u],[y,v])
        yield i+1,east,north
def read():
    d=np.load(D/'zfeatures.npz')
    return dict(zip(d['index'],d['m'].transpose(1,0,2)))
def show():
    q=read()
    for i,u,v in traces():print('trace',i,np.round(u),np.round(v))
    fig,axs=plt.subplots(4,1,figsize=(13,9),layout='constrained',sharex=True)
    span=(BINS>=40000)&(BINS<136000)
    cross=(V>=10300)&(V<18500)
    for k,axis in zip(['tone','cross','along','spread'],axs):
        a=q[k][span][:,cross]
        vm=np.nanpercentile(a,[5,95])
        axis.imshow(a,extent=(10300,18500,136,40),aspect='auto',vmin=vm[0],vmax=vm[1],cmap='cividis')
        for p in range(11200,19000,1600):axis.axvline(p,color='white',ls=':',lw=.8)
        for i,u,v in traces():axis.plot(v,u*.001,color='red',lw=.8)
        axis.set_ylabel(k);axis.set_ylim(136,40)
    fig.savefig(D/'zdiagnose.png',dpi=95)
    yn=np.nanmedian(q['cross'][span],axis=0)
    tt=np.nanmedian(q['tone'][span],axis=0)
    for k in range(-10,15):
        z=np.abs(V-1600*k)<800
        if np.isnan(yn[z]).all():continue
        print(k,round(1600*k),np.nanpercentile(tt[z],[10,50,90]).round(1),np.nanpercentile(yn[z],[10,50,90]).round(1),V[z][np.nanargmin(yn[z])]-k*1600,V[z][np.nanargmax(yn[z])]-k*1600)
if __name__=='__main__':show()

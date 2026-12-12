"""Recover visible position markers from Movie S1 using map ticks, colour and ring shape."""
import av
from scipy.signal import fftconvolve
from archive import get
import numpy as np
COLORS={'red':(2410,(255,0,0)), 'blue':(2632,(0,0,255)), 'green':(3003,(102,204,0)), 'purple':(3306,(153,102,204)), 'orange':(7228,(255,165,0))}
COL1,ROW1=140,220
def decode():
    p=get('Feb25_animation.mp4')
    with av.open(str(p)) as f:
        stamps=[]
        area=[]
        for a in f.decode(video=0):
            im=a.to_ndarray(format='rgb24')
            stamps.append(im[45:80,60:224,0]<100)
            area.append(im[ROW1:470,COL1:412])
    d=np.count_nonzero(np.diff(np.asarray(stamps),axis=0),axis=(1,2))
    idx=np.r_[0,np.flatnonzero(d>30)+1,len(stamps)]
    assert len(idx)==156 and np.isin(np.diff(idx),[4,5]).all()
    return np.asarray(area),idx
def ticks():
    # Midpoints of the dark tick pixels at row 480, column 59.
    return np.polyfit([50,60,70,80,90,100,110],[137.5,256,375,494,613,731.5,850],1),np.polyfit(
        [-5,-10,-15,-20,-25,-30,-35],[115,174.5,234,293,353,412,472],1)
def pick(im):
    # Search for a dark circular contour around a marker-coloured disc.
    im=im.astype('f4')
    x=np.arange(-8,9)
    rr=np.hypot(x[None,:],x[:,None])
    ring=np.exp(-.5*((rr-7.05)/.65)**2)
    ring/=ring.sum()
    kernel=(rr<=5.25).astype('f4')
    kernel/=kernel.sum()
    intensity=im.mean(axis=2)
    rim=fftconvolve(intensity,ring,mode='same')
    for k,(i,c) in COLORS.items():
        col=np.exp(-np.sum((im-np.array(c))**2,axis=2)/(2*58**2))
        fg=fftconvolve(col,kernel,mode='same')
        score=fg*np.clip((135-rim)/85,0,1)
        score[:9]=score[-9:]=0
        score[:,:9]=score[:,-9:]=0
        y,x=np.unravel_index(np.argmax(score),score.shape)
        yield k,score[y,x],x+COL1,y+ROW1,fg[y,x],rim[y,x]

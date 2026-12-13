"""Diagnostic alignment of compact dark regions with mosaic lane edges."""
import argparse
import numpy as np
import cv2
from snippets import scores,cut
from waitt import ordered,inventory
from contacts import CACHE
cv2.setNumThreads(1)


def angle(x):
    # A two-sided axis, measured clockwise from the raster column axis.
    return np.degrees(np.angle(x))%180


def heading(image):
    sub=(image[::4,::4]<255).astype('uint8')*255
    mask=cv2.morphologyEx(sub,cv2.MORPH_CLOSE,np.ones((7,7),'uint8'))
    edges=cv2.Canny(mask,30,90)
    lines=cv2.HoughLinesP(edges,1,np.pi/720,30,minLineLength=65,maxLineGap=6)
    if lines is None:return np.nan,0
    x,y,p,q=lines.reshape(-1,4).T
    w=(p-x)+1j*(q-y)
    # Dominant direction from the longest masked boundary segments.
    z=(abs(w)**2*(w/abs(w))**2).sum()/(abs(w)**2).sum()
    return np.degrees(np.angle(z))*.5%180,abs(z)


def blob(x,r,c,m,std,fraction):
    p=cut(x,r,c,28)
    u=(m-cv2.blur(p.astype('f'),(3,3)))/std
    th=max(3.,u[28,28]*fraction)
    labels=cv2.connectedComponents((u>=th).astype('uint8'),connectivity=8)[1]
    j=labels[28,28]
    if not j:return np.zeros(5)
    y,x=np.nonzero(labels==j)
    edge=np.any((y==0)|(x==0)|(x==55)|(y==55))
    if len(x)<5:return np.zeros(5)
    v,b=np.linalg.eigh(np.cov(np.stack((x,y)),ddof=0))
    span=4*np.sqrt(np.maximum(0,v))
    return [len(x),angle(b[0,1]+1j*b[1,1]),*span,edge]


def study(count,minimum=10,fraction=.5):
    tab=inventory()
    p=scores(count,'contrast')
    rows=[]
    for uid in ordered()[:count]:
        path=CACHE/f'blobs_{uid}_{minimum:g}_{fraction:g}.npy'
        if not path.exists():
            image=tab[uid].read()
            hd,conf=heading(image)
            out=[]
            for _,r,c,s,m,d in p[(p[:,0]==uid)&(p[:,3]>=minimum)]:
                vals=blob(image,int(r),int(c),m,d,fraction)
                out.append([uid,r,c,s,hd,conf,*vals])
            np.save(path,np.array(out).reshape(-1,11))
            del image
        a=np.load(path); rows.append(a)
        if len(a):print(uid,len(a),'edge direction & coherence',a[0,4:6].round(2))
    a=np.vstack(rows)
    offset=np.abs((a[:,7]-a[:,4]+90)%180-90)
    for t in (10,20,30,40,50):
        high=(a[:,3]>=t)
        valid=high&(a[:,6]>=8)&(a[:,10]==0)&(a[:,5]>.6)
        size=(a[:,9]>=10)&(a[:,9]<=25)
        narrow=(a[:,9]>1.6*a[:,8])
        for name,mask in [('usable',valid),('elongated',valid&narrow),('size',valid&narrow&size)]:
            if not mask.any():continue
            print('threshold',t,'of',high.sum(),name,mask.sum(),'within 10 deg',sum(mask&(offset<10)),
                  'within 20 deg',sum(mask&(offset<20)),'median',round(float(np.median(offset[mask])),2))
    print('largest',np.round(a[np.argsort(-a[:,3])[:5]],2).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=7)
    p.add_argument('--fraction',type=float,default=.5)
    a=p.parse_args()
    study(a.count,fraction=a.fraction)

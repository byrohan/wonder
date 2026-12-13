"""Independent compact texture screen in the 1 m Waitt mosaics.

A contact here just means an extreme local contrast. Never navigate from
these data. See waitt.py for attribution and data-use conditions.
"""
import argparse, time
import numpy as np
import cv2
from waitt import inventory,ordered,ROOT

BIN=96
FLANK=48
NAMES=['dark','light','contrast','broad']
CACHE=ROOT/'screen'
cv2.setNumThreads(1)


def blur(a,n):
    return cv2.boxFilter(a,cv2.CV_32F,(n,n),normalize=True,borderType=cv2.BORDER_CONSTANT)


def ring(x,a=37,b=81):
    return (b*b*blur(x,b)-a*a*blur(x,a))/(b*b-a*a)


def screen(x):
    # A smoothed sample in the reference ring contributes only if
    # every raw pixel in its 3 m kernel is valid.
    valid=(x<255).astype('f')
    complete=(blur(valid,3)>.999).astype('f')
    ok=ring(complete)
    good=(ok>.975)&(blur(valid,35)>.999)
    ok=np.maximum(.01,ok)
    smooth=blur(x,3)
    m=ring(smooth*complete)/ok
    std=np.sqrt(np.maximum(0,ring(smooth*smooth*complete)/ok-m*m)+5**2)
    dark=(m-smooth)/std
    bright=(smooth-m)/std
    extreme=cv2.dilate(bright,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(25,25)))
    pair=np.maximum(0,dark)*np.sqrt(np.maximum(0,extreme))
    broad=(m-blur(x,9))/std
    return good,m,std,[dark,bright,pair,broad]


def winners(a):
    # Global memory bound is one uint8 raster plus a padded processing block.
    h,w=a.shape
    rows=[]
    for y in range(0,h,BIN*10):
        for x in range(0,w,BIN*16):
            if not (a[y:y+BIN*10,x:x+BIN*16]!=255).any():continue
            n=min(10,(h-y+BIN-1)//BIN)
            p=min(16,(w-x+BIN-1)//BIN)
            raw=np.full((n*BIN+2*FLANK,p*BIN+2*FLANK),255,np.uint8)
            y0,x0=max(0,y-FLANK),max(0,x-FLANK)
            cut=a[y0:y+n*BIN+FLANK,x0:x+p*BIN+FLANK]
            v,u=y0-y+FLANK,x0-x+FLANK
            raw[v:v+cut.shape[0],u:u+cut.shape[1]]=cut
            g,mean,std,scores=screen(raw)
            def view(z):
                v=z[FLANK:-FLANK,FLANK:-FLANK]
                return v.reshape(n,BIN,p,BIN).transpose(0,2,1,3).reshape(n*p,-1)
            count=view(g).sum(1)
            observed=view(raw<255).sum(1)
            r=np.flatnonzero(observed>0)
            if not len(r):continue
            info=[y+(r//p)*BIN,x+(r%p)*BIN,observed[r],count[r]]
            for z in scores:
                z[~g]=-1.e5
                b=view(z)
                k=b.argmax(1)[r]
                i=(r//p)*BIN+k//BIN
                j=(r%p)*BIN+k%BIN
                info.extend([y+i,x+j,b[r,k],mean[FLANK+i,FLANK+j],std[FLANK+i,FLANK+j]])
            rows.append(np.column_stack(info))
    return np.vstack(rows)


def scan(tile):
    path=CACHE/f'{tile.uid}.npz'
    if path.exists():return
    t=time.monotonic()
    image=tile.read()
    data=winners(image)
    total=data[:,2].sum()
    used=data[:,3].sum()
    assert total==np.sum(image<255)
    print(tile.uid,tile.name,image.shape,'every valid pixel',int(total),'usable',int(used),
          'share',round(used/total,4),'maxima',data[:,6::5].max(0).round(2),
          'seconds',round(time.monotonic()-t,2),flush=True)
    temp=path.with_suffix('.part.npz')
    np.savez_compressed(temp,items=data.astype('f'),dims=image.shape)
    temp.replace(path)


def run(num,watch):
    CACHE.mkdir(exist_ok=True,parents=True)
    alltiles=inventory()
    ids=ordered()[:num]
    end=time.monotonic()+watch*60.
    while True:
        todo=[i for i in ids if not (CACHE/f'{i}.npz').exists()]
        if not todo:break
        ready=[i for i in todo if alltiles[i].path.exists()]
        for i in ready:scan(alltiles[i])
        if not ready:
            if time.monotonic()>=end:
                print('still missing',len(todo),flush=True)
                break
            time.sleep(30)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=7)
    p.add_argument('--watch',type=int,default=0,help='minutes to watch for newly cached images')
    a=p.parse_args()
    run(a.count,a.watch)

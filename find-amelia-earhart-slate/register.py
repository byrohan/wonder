"""Register two separately named 1 m mosaics by surrounding texture only."""
import argparse
import time
import numpy as np
import cv2
from waitt import inventory,ROOT
from snippets import cut
cv2.setNumThreads(1)
DIR=ROOT/'register'


def prep(x,kind='band'):
    # Local background normalized with a small floor. White pixels have
    # uncertain validity in the released mosaics.
    good=(x<255).astype('f')
    xf=x.astype('f')
    def b(z,n):return cv2.blur(z,(n,n))
    def sm(n):return b(xf*good,n)/np.maximum(b(good,n),.05)
    f=sm(3)
    g=sm(35)
    mask=((b(good,7)>.90)&(b(good,35)>.95)).astype('f')
    v=f-g
    scale=np.sqrt(b(v*v,51)+36.)
    if kind=='band':value=np.clip(v/scale,-4,4)
    elif kind=='dark':value=np.clip(-v/scale-.5,0,5)
    elif kind=='texture':value=b(np.minimum(np.abs(v),60),7)/scale-0.65
    elif kind=='wide':value=np.clip((sm(7)-sm(51))/scale,-4,4)
    else:raise ValueError(kind)
    return value*mask,mask


def align(a,b,pa,pb,h=180,s=64,kind='band',hole=40):
    # Search (dr,dc) in the second mosaic at unit increments. The inner
    # hole is removed after filtering and before the masked correlation.
    margin=44
    t=h+margin
    xa,va=prep(cut(a,*pa,t),kind)
    xb,vb=prep(cut(b,*pb,t+s),kind)
    xa,va=[m[margin:-margin,margin:-margin].copy() for m in (xa,va)]
    xb,vb=[m[margin:-margin,margin:-margin].copy() for m in (xb,vb)]
    if hole:
        va[h-hole:h+hole,h-hole:h+hole]=0
        xa[va==0]=0
    def corr(u,v):
        return cv2.matchTemplate(v,u,cv2.TM_CCORR)
    both=corr(va,vb)
    numer=corr(xa,xb)
    denom=np.sqrt(np.maximum(.001,corr(va,xb*xb)*corr(xa*xa,vb)))
    score=numer/denom
    score[both<.55*(4*h*h-4*hole*hole)]=-1.
    i,j=np.unravel_index(np.argmax(score),score.shape)
    peak=score[i,j]
    before=score[s,s]
    yy,xx=np.ogrid[-i:2*s+1-i,-j:2*s+1-j]
    second=score[xx*xx+yy*yy>=15**2].max()
    return [i-s,j-s,peak,before,second,both[i,j]/(4*h*h-4*hole*hole)]


def translate(q,r):
    return np.rint([r.box[3]-q.box[3],q.box[0]-r.box[0]]).astype(int)


def experiment(i,j,a,b,q,r,spacing=200,h=180,s=64,kind='band',hole=40):
    dr,dc=translate(q,r)
    rows=[]
    for y in range(spacing//2,len(b),spacing):
        for x in range(spacing//2,b.shape[1],spacing):
            u,v=y-dr,x-dc
            if not (h<=u<a.shape[0]-h and h<=v<a.shape[1]-h):continue
            if not (h<=y<len(b)-h and h<=x<b.shape[1]-h):continue
            if (a[u-h:u+h:4,v-h:v+h:4]<255).mean()<.5:continue
            if (b[y-h:y+h:4,x-h:x+h:4]<255).mean()<.5:continue
            d=align(a,b,(u,v),(y,x),h,s,kind,hole)
            if d[2]>-.9:rows.append([i,j,u,v,y,x,*d])
    return np.asarray(rows,dtype=float).reshape(-1,12)


def ids(i,j,spacing=200,h=180,s=64,kind='band',hole=40):
    DIR.mkdir(exist_ok=True,parents=True)
    path=DIR/f'{i}_{j}_{spacing}_{h}_{s}_{kind}_{hole}.npy'
    if path.exists():return np.load(path)
    tab=inventory()
    q,r=tab[i],tab[j]
    z=experiment(i,j,q.read(),r.read(),q,r,spacing,h,s,kind,hole)
    np.save(path,z)
    return z


def report(z):
    if not len(z):
        print('no usable overlap')
        return
    ok=(z[:,8]>=.15)&(z[:,8]-z[:,10]>.05)
    print('windows',len(z),'distinct peaks',ok.sum(),'median zero/best',np.median(z[:,[9,8]],0).round(3))
    t=z[ok]
    if len(t):
        d=np.linalg.norm(t[:,6:8],axis=1)
        print('peak drow,dcol',np.median(t[:,6:8],0),'distance p10/50/90',np.percentile(d,[10,50,90]).round(1),
              'distance>18m',sum(d>18))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('first',type=int)
    p.add_argument('second',type=int)
    p.add_argument('--kind',default='band')
    p.add_argument('--spacing',type=int,default=200)
    p.add_argument('--half',type=int,default=180)
    p.add_argument('--shift',type=int,default=64)
    p.add_argument('--hole',type=int,default=40)
    a=p.parse_args()
    t=time.monotonic()
    z=ids(a.first,a.second,a.spacing,a.half,a.shift,a.kind,a.hole)
    report(z)
    if len(z):print('top',np.round(z[z[:,8].argsort()[::-1][:3],2:],3).tolist())
    print('seconds',round(time.monotonic()-t,2))

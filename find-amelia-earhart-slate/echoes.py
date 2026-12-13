"""Predict second-mosaic echoes from the surrounding seabed.

At 1 m spacing, 0-based. Noncommercial research with MGDS Waitt data.
See OPPOSITE.md for data, attribution and limitations. This does not test
whether two tiles are based on different soundings or different passes.
"""
import argparse,time
import numpy as np
import cv2
from functools import lru_cache
from contacts import CACHE,screen
from snippets import cut
from overlap import eligible
from register import prep,translate
import orientation

DIR=CACHE/'twins'
R=12
DISKS=np.rint(np.concatenate([np.zeros((1,2))]+[
    r*np.column_stack((np.sin(np.arange(n)*2*np.pi/n),np.cos(np.arange(n)*2*np.pi/n)))
    for n,r in [(8,34),(16,68)]])).astype(int)
assert len(np.unique(DISKS,axis=0))==25
labels='uid r c score uid2 predR predC dr dc peak runner support nr'.split()
fields='offsetR offsetC n r c score dark bright broad area angle minor major edge'.split()


def match(a,b,pa,pb,h=285,s=64):
    # Two holes fixed in the original images, BEFORE shifting. Every
    # possible check disc stays within 64+68+12 m of nominal in B.
    # prep looks 17+25 pixels away, hence the extra margin.
    def ref(x,p,n,r):
        u,v=prep(cut(x,*p,n+44),'dark')
        u=u[44:-44,44:-44].copy()
        v=v[44:-44,44:-44].copy()
        for t in [u,v]:t[n-r:n+r+1,n-r:n+r+1]=0
        return u,v
    xa,va=ref(a,pa,h,125)
    xb,vb=ref(b,pb,h+s,s+126)
    def corr(u,v):return cv2.matchTemplate(v,u,cv2.TM_CCORR)
    both=corr(va,vb)
    scale=np.sqrt(np.maximum(.01,corr(va,xb*xb)*corr(xa*xa,vb)))
    score=corr(xa,xb)/scale
    # Denominator for support uses the zero-shift common ring.
    total=(2*h)**2-(2*(s+126)+1)**2
    score[both<.55*total]=-1
    i,j=np.unravel_index(np.argmax(score),score.shape)
    if score[i,j]<0:return None
    yy,xx=np.ogrid[-i:2*s+1-i,-j:2*s+1-j]
    second=score[xx*xx+yy*yy>=15**2].max()
    return np.array([i-s,j-s,score[i,j],second,both[i,j]/total])


def measure(b,centre):
    h=135
    sub=cut(b,*centre,h)
    good,m,d,(dark,bright,z,broad)=screen(sub)
    # Winner of the same statistic within 12 m at each of 25 positions.
    row,col=np.ogrid[-R:R+1,-R:R+1]
    r,c=np.nonzero(row*row+col*col<=R*R)
    rows=r[None,:]-R+h+DISKS[:,0,None]
    cols=c[None,:]-R+h+DISKS[:,1,None]
    valid=good[rows,cols]
    n=valid.sum(1)
    u=np.where(valid,z[rows,cols],-1).argmax(1)
    out=np.zeros((len(DISKS),len(fields)))
    for a,(v,w) in enumerate(DISKS):
        out[a,:3]=[v,w,n[a]]
        if n[a]==0:continue
        i=rows[a,u[a]];j=cols[a,u[a]]
        out[a,3:9]=[centre[0]+i-h,centre[1]+j-h,z[i,j],dark[i,j],bright[i,j],broad[i,j]]
        out[a,9:]=orientation.blob(sub,i,j,m[i,j],d[i,j],.5)
    return out


@lru_cache(16)
def contacts(uid,minimum):
    with np.load(CACHE/f'{uid}.npz') as f:
        a=f['items']
    return a[(a[:,3]>0)&(a[:,16]>=minimum),14:19].astype(float)


def select(q,r,minimum):
    z=contacts(q.uid,minimum)
    d=translate(q,r)
    dims=np.rint([r.box[3]-r.box[2],r.box[1]-r.box[0]])
    return z[((z[:,:2]+d>=0)&(z[:,:2]+d<dims)).all(1)]


def path(q,r,minimum):
    return DIR/f'{q.uid}-{r.uid}-{minimum:g}.npz'


def pair(q,r,minimum=10):
    out=path(q,r,minimum)
    if out.exists():return
    t=time.monotonic()
    tasks=[select(q,r,minimum),select(r,q,minimum)]
    meta=[];observed=[]
    if any(map(len,tasks)):
        a,b=q.read(),r.read()
        for p,o,x,y,block in [(q,r,a,b,tasks[0]),(r,q,b,a,tasks[1])]:
            d=translate(p,o)
            for i,j,z,_,_ in block:
                u=np.array([i,j],int)
                v=u+d
                if (cut(y,*v,80)[::4,::4]<255).mean()<.12:continue
                if (cut(y,*v,285)[::5,::5]<255).mean()<.26:continue
                reg=match(x,y,u,v)
                if reg is None:continue
                data=measure(y,v+reg[:2].astype(int))
                meta.append([p.uid,i,j,z,o.uid,*v,*reg,(data[:,2]==441).sum()])
                observed.append(data)
    tmp=out.with_suffix('.part.npz')
    zz=np.array(meta).reshape(-1,len(labels))
    yy=np.array(observed).reshape(-1,len(DISKS),len(fields))
    np.savez_compressed(tmp,reg=zz,discs=yy.astype('f'))
    tmp.replace(out)
    if len(zz):print('pair',q.uid,r.uid,'reg',len(zz),'full',sum(zz[:,-1]==25),
                     'sec',round(time.monotonic()-t,1),flush=True)


def run(count,minimum,watch):
    DIR.mkdir(exist_ok=True,parents=True)
    pending=list(eligible(count))
    start=time.monotonic()
    while True:
        pending=[(q,r) for q,r in pending if not path(q,r,minimum).exists()]
        if not pending:break
        ready=[(q,r) for q,r in pending if all((CACHE/f'{k.uid}.npz').exists() for k in (q,r))]
        if ready:
            for q,r in ready:pair(q,r,minimum)
        else:
            if time.monotonic()-start>60*watch:break
            time.sleep(60)
    print('pending',len(pending))


def check():
    rng=np.random.default_rng(301)
    for off in [(0,0),(-41,15),(27,-58),(64,-64)]:
        x=rng.integers(60,210,size=(850,850),dtype='uint8')
        y=np.roll(x,off,axis=(0,1))
        centre=[425,425]
        one=match(x,y,centre,centre)
        np.testing.assert_array_equal(one[:2],off)
        for a,r in [(x,80),(y,144)]:a[425-r:426+r,425-r:426+r]=255
        two=match(x,y,centre,centre)
        np.testing.assert_allclose(one,two,atol=1.e-6)
        print('recovered shift, masked difference',off,abs(one-two).max())
    assert np.linalg.norm(DISKS[:,None]-DISKS[None,:],axis=2)[np.triu_indices(25,1)].min()>24
    y=rng.integers(60,210,size=(470,470),dtype='uint8')
    data=measure(y,[220,220])
    full=screen(y)[3][2]
    for a,b,n,r,c,z,*_ in data:
        assert n==441
        v,w=np.ogrid[-220-a:250-a,-220-b:250-b]
        np.testing.assert_allclose(full[v*v+w*w<=144].max(),z,atol=.001)
    print('25 discs match full field')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=100)
    p.add_argument('--minimum',type=float,default=10)
    p.add_argument('--watch',type=int,default=0)
    p.add_argument('--check',action='store_true')
    k=p.parse_args()
    if k.check:check()
    else:run(k.count,k.minimum,k.watch)

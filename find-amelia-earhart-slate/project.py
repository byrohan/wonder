"""Can we associate an opposing raw view without fitting the selected echo?

SJ0901. Research only, CC BY-NC-SA 3.0 US. See RETURN.md and SONAR.md.
All coordinates are for comparing the files, not for navigation.
"""
import argparse,time
from pathlib import Path
import numpy as np
import cv2
from scipy.ndimage import gaussian_filter1d
from waitt import inventory
from snippets import cut
from raw import ROOT,Line,FILES

cv2.setNumThreads(1)
R=118
J=120
S=R+J+20
POINT=(318985,1486,5458)
VIEWS=(355159,355607,355149,355624)
FILES0=Path('opposing.sha256')


def register():
    for row in FILES0.read_text().splitlines():
        uid,name,size,digest=row.split()
        FILES[int(uid)]=(Path(name).name.split('.')[0],digest,None,None)


def cart(line,center,speed=1500,sd=4):
    # Accumulate all port returns onto the nearest 1 m bins. Handle
    # the occasional zero altitude by linear interpolation.
    a=line.alt
    ok=np.flatnonzero(a>5.)
    h=np.interp(np.arange(len(a)),ok,a[ok])
    xy=gaussian_filter1d(line.xy[:,0]+1j*line.xy[:,1],6)-complex(*center)
    angle=gaussian_filter1d(np.unwrap(np.deg2rad(line.heading)),sd)
    unit=-np.exp(-1j*angle)
    slant=np.arange(line.a.shape[1])*line.interval[0]*speed/2
    n=2*S+1
    count=np.zeros(n*n)
    total=np.zeros(n*n)
    for i in range(0,len(xy),100):
        sel=slice(i,i+100)
        dist2=slant[None,:]**2-h[sel,None]**2
        p=xy[sel,None]+unit[sel,None]*np.sqrt(dist2.clip(0))
        r=S-np.rint(p.imag).astype(int)
        c=S+np.rint(p.real).astype(int)
        good=(r>=0)&(r<n)&(c>=0)&(c<n)&(dist2>0)
        ids=r[good]*n+c[good]
        count+=np.bincount(ids,minlength=n*n)
        total+=np.bincount(ids,weights=line.a[sel][good],minlength=n*n)
    return total.reshape(n,n),count.reshape(n,n),xy,unit,h


def contrast(a,b):
    def g(x,s):return cv2.GaussianBlur(x.astype('f'),(0,0),s)
    m=g(b,1.)
    valid=m>.02
    x=g(a,1.)/m.clip(.02)
    u=np.log1p(x)
    z=g(u*valid,8)/g(valid,8).clip(.1)-u
    return z*valid,valid


def maps(centre):
    tab=inventory()
    for k in [318985,318983]:
        obj=tab[k]
        dr,dc=obj.box[3]-centre[1],centre[0]-obj.box[0]
        m=cut(obj.read(),int(round(dr)),int(round(dc)),S+1)[1:,1:]
        dark,ok=contrast(m*(m<255),(m<255)*1.)
        yield k,dark,ok


def corr(raw,ok,template,mask):
    # Pearson correlation for each shift on jointly valid pixels.
    def dot(a,b):
        return cv2.matchTemplate(a.astype('f'),b.astype('f'),cv2.TM_CCORR)
    r=raw[S-R-J:S+R+J+1,S-R-J:S+R+J+1]
    u=ok[S-R-J:S+R+J+1,S-R-J:S+R+J+1]
    t=template[S-R:S+R+1,S-R:S+R+1]
    count=dot(u,mask)
    n=count.clip(1)
    a,b=dot(r,mask),dot(u,t*mask)
    da=dot(r*r,mask)-a*a/n
    db=dot(u,t*t*mask)-b*b/n
    c=dot(r,t*mask)-a*b/n
    return np.where(count>=.7*mask.sum(),c/np.sqrt((da*db).clip(1.e-8)),-2.)


def fit(line,centre,maps0,speed,sd=4):
    u,m,xy,beam,height=cart(line,centre,speed,sd)
    raw,ok=contrast(u,m)
    raw=-raw
    r,c=np.mgrid[-R:R+1,-R:R+1]
    for uid,t,keep in maps0:
        h=keep[S-R:S+R+1,S-R:S+R+1]&(np.hypot(r,c)>=45)
        # A 40 m gap between train and test limits shared texture.
        a=corr(raw,ok,t,h&(c<-20))
        b=corr(raw,ok,t,h&(c>20))
        both=corr(raw,ok,t,h)
        def mx(x):return np.unravel_index(x.argmax(),x.shape)
        p,q,best=mx(a),mx(b),mx(both)
        row,col=np.array(best)-J
        # Positive row offset means nominal raw data place the
        # central target south of the nominal image position.
        pos=col-1j*row
        vec=(pos-xy)*np.conj(beam)
        w=np.argmin(abs(vec.imag))
        sample=np.hypot(vec[w].real,height[w])/(line.interval[0]*speed/2)
        patch=raw[S+row-14:S+row+15,S+col-14:S+col+15]
        off=np.array(mx(patch))-14
        core=raw[S+row-75:S+row+76,S+col-75:S+col+76]
        print(line.uid,uid,speed,sd,'left / right withheld',round(float(b[p]),3),round(float(a[q]),3),
              'outside peak',round(float(both[best]),3),'dr dc',row,col,
              'difference',round(np.linalg.norm(np.subtract(p,q)),2),
              'nominal ping sample',int(line.ping[w]),round(sample,1),
              'core peak off',off.tolist(),'vs rms',round(float(patch.max()/core.std()),2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--research',action='store_true',required=True)
    p.add_argument('--uids',nargs='+',type=int,default=VIEWS)
    a=p.parse_args()
    register()
    uid,r,c=POINT
    loc=inventory()[uid].locate(r,c)
    maps0=list(maps(loc))
    for uid in a.uids:
        new=not (ROOT/f'{uid}.tar').exists()
        line=Line(uid,channel=0)
        print('raw',uid,len(line.t),'zero altitude',sum(line.alt==0),'median altitude',np.median(line.alt),
              'heading',np.mean(line.heading),flush=True)
        for speed,sd in [(1500,4),(1538,4),(1500,2),(1500,8)]:fit(line,loc,maps0,speed,sd)
        if new:time.sleep(50)

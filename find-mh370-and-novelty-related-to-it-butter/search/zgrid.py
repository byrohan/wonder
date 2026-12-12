"""Uniform sample of the GP display in the frame of the published Z2 chart lines."""
from .gp_trials import *
from .gp_layout import positions
from .terrain_grid import pix
V=np.arange(-20000,24800,10)+5  # positive NW
U=np.arange(-200000,160000,25)+12.5 # positive NE
def ll(u,v):
    return BACK.transform(ZERO[0]+DIR[0]*u+NW[0]*v,ZERO[1]+DIR[1]*u+NW[1]*v)
def grid():
    dest=D/'zgrid.npy'
    if not dest.exists():
        layers=open_all()
        # Group reads by cross-line window. Avoid reading a 44 km diagonal in one call.
        a=np.zeros((len(U),len(V)),np.uint8)
        for i in range(0,len(U),200):
            for j in range(0,len(V),400):
                sl=slice(i,i+200),slice(j,j+400)
                x,y=ll(U[sl[0],None],V[None,sl[1]])
                z=take(layers['gp'],x,y)
                assert z.max()<256
                a[sl]=z
            if i%2000==0:print(i,flush=True)
        for s in layers.values():s.close()
        np.save(dest,a)
    return np.load(dest,mmap_mode='r')
def extract(a):
    # Per km, 10 m bins. Differences are between matched neighbours in the image.
    def avg(x,m):
        y=np.where(m,x,0).reshape(40,-1)
        n=m.reshape(40,-1).sum(0)
        return np.where(n>=25,y.sum(0)/np.maximum(1,n),np.nan)
    feat=['support','q243','tone','spread','cross','along','edge','maxjump']
    r=np.empty((len(U)//40,len(feat),len(V)),dtype='f4')
    for j in range(0,len(U),40):
        v=a[j:j+40].astype(float)
        m=v>0
        vals=avg(v,m)
        sd=np.sqrt(np.maximum(avg(v*v,m)-vals*vals,0))
        x=v-np.roll(v,1,axis=1);mx=m&np.roll(m,1,axis=1);mx[:,0]=False
        y=v-np.roll(v,1,axis=0);my=m&np.roll(m,1,axis=0);my[0]=False
        r[j//40]=[m.mean(0),(v==243).mean(0),vals,sd,avg(abs(x),mx),avg(abs(y),my),avg(x,mx),avg(abs(x)>=50,mx)]
    np.savez(D/'zfeatures.npz',index=feat,m=r)
if __name__=='__main__':
    a=grid();print(a.shape,flush=True)
    extract(a)

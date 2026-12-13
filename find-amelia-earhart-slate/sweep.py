"""Sensitivity of an apparent along-track length to beam rotation.

Use auxiliary records within the same two files to check velocity,
attitude and timing independently of the resampled TIFF coordinates.
"""
from raw import Line,FILES,acquire
from scipy.ndimage import gaussian_filter
import struct
import numpy as np


class Motion:
    def __init__(self,line):
        b=acquire(line.uid)
        i=0;prev=0;data=[]
        while i<len(b):
            kind,n=struct.unpack_from('<4xH6xI',b,i)
            i+=16
            if kind in (2111,2080):
                sec,ms=struct.unpack_from('<ii',b,i)
                stamp=sec%86400+ms*.001
            if kind==2111:
                assert n==12
                receipt=stamp
            if kind==2080:
                assert prev==2111 and n==72
                flags,d1,d2,d3,d4,vx,vy=struct.unpack_from('<I4i2h',b,i+12)
                dep,pit,rol,hd,sa,temp,sound=struct.unpack_from('<HhhHHhh',b,i+44)
                assert flags==8163 and vx==0 and d1==d2==d3==d4
                data.append([receipt,stamp,vy*.001,d1*.01,dep*.1,pit*.01,rol*.01,hd*.01,sound])
            i+=n;prev=kind
        self.buf=np.array(data)
        self.line=line
        self.rx,self.src=self.buf[:,:2].T
        assert np.all(np.diff(self.rx)>0)
        self.backward=int(np.sum(np.diff(self.src)<0))
        self.t=line.t
        self.d=self.rx-self.src
        self.median=np.median(self.d)
        # Occasional whole-second excursions reverse the external clock.
        # Exclude times more than 0.50 s away from the median offset.
        self.mask=abs(self.d-self.median)<.5
        assert np.all(np.diff(self.src[self.mask])>0)
        # Fit only away from the selected feature.
        select=(abs(self.t-self.t[line.ip])>40)&(self.t<self.rx[-1]-2)&(self.t>self.rx[0]+2)
        def diff(lag):
            fit=self.sense(self.src,lag)
            return np.median(abs(fit[select,5]-line.heading[select]))
        grid=np.arange(500,1001)*.01
        loss=np.array([diff(t) for t in grid])
        self.lag=grid[loss.argmin()]

    def sense(self,clock,lag=0.):
        keep=self.mask if clock is self.src else slice(None)
        return np.stack([np.interp(self.t-lag,clock[keep],u[keep]) for u in self.buf[:,2:].T],1)

    def modes(self):
        a=self.line
        v=self.sense(self.rx)
        yield 'trace',np.c_[a.speed,a.alt,a.depth,a.pitch,a.roll,a.heading,v[:,-1]]
        yield 'receipt',v
        yield 'fit',self.sense(self.src,self.lag)
        yield 'source',self.sense(self.src)
        for d in (-.5,.5):
            yield 'fit%+.1f'%d,self.sense(self.src,self.lag+d)


def peak(a,level=12.,smooth=(.55,5),iq=0):
    p,s=a.ip,a.isamp
    box=a.a[p-36:p+37,s-650:s+650]
    f=gaussian_filter(box,smooth)
    db=20*np.log10(f/np.median(f))
    if iq:
        import cv2
        use=db>=level
        _,regions=cv2.connectedComponents(use.astype('uint8'))
        tag=regions[36,650]
        assert tag>0
        ii,jj=np.nonzero(regions==tag)
    else:
        ii,kk=np.nonzero(db[:,600:701]>=level)
        jj=kk+600
    assert len(ii)>0
    return ii-36+p,jj-650+s


def project(a,sensors,ii,jj,pitch=True,heading=True,speed=None,height=0.):
    v,alt,depth,pit,roll,hd,c=sensors.T
    p=a.ip
    # Vehicle path uses the logged speed, heading and trapezoidal steps.
    # Reference direction is a mean for the local leg rather than one ping.
    ref=np.median(hd[p-20:p+21])
    theta=np.radians(hd-ref)
    def integrate(y):
        value=np.r_[0,np.cumsum((y[1:]+y[:-1])*.5*np.diff(a.t))]
        return value-value[p]
    u=integrate(v*np.cos(theta))[ii]
    b=integrate(v*np.sin(theta))[ii]
    rng=(c[ii] if speed is None else speed)*a.interval[ii]*jj/2
    h=alt[ii]-height
    ahead=h*np.tan(np.radians(pit[ii])) if pitch else np.zeros(len(ii))
    across=np.sqrt(rng*rng-h*h-ahead*ahead)
    ang=theta[ii] if heading else theta[ii]*0
    # Starboard ray expressed in along-track and rightward coordinates.
    x=u+ahead*np.cos(ang)-across*np.sin(ang)
    y=b+ahead*np.sin(ang)+across*np.cos(ang)
    return np.column_stack([u,x,y,rng])


def check(a):
    m=Motion(a)
    print(a.uid,'DVL',len(m.rx),m.backward,(~m.mask).sum(),'receipt minus source sec',np.round(np.percentile(m.d,[0,5,50,95,100]),3),
          'fit lag',m.lag,'sound m/s',np.unique(m.buf[:,-1]))
    for label,b in m.modes():
        print('mode',label,'median abs heading err',round(np.median(abs(b[:,5]-a.heading)),4))
        for level in [9.,12.,15.,18.]:
            ii,jj=peak(a,level)
            w=project(a,b,ii,jj)
            yaw=project(a,b,ii,jj,pitch=False)
            print('dB',int(level),'pings',min(ii)-a.ip,max(ii)-a.ip,'ranges',min(jj)-a.isamp,max(jj)-a.isamp,
                  'span vehicle, yaw only, yaw+pitch, cross-track, slant',
                  np.round([np.ptp(w[:,0]),np.ptp(yaw[:,1]),*np.ptp(w[:,1:],axis=0)],3))
        if label in ('trace','fit'):
            u=np.arange(a.ip-5,a.ip+8)
            v=project(a,b,u,np.full(len(u),a.isamp))
            print(label,'heading',b[u,5].round(2).tolist(),'x',np.round(v[:,1]-v[5,1],2).tolist())


if __name__=='__main__':
    for i in FILES:check(Line(i))

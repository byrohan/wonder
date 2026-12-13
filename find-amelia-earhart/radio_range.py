"""Does the wording 'at least 60 miles south' alter the delay result?

Apply distance conditions to the aircraft at the call time, not to the
projected ship or the earlier sight. No independence of reports assumed.
"""
from pyproj import Geod
from sight_window import Observer,block,Winds,WINDOWS,NAMES
from encounter import NAURU
import numpy as np
from pathlib import Path
import argparse

G=Geod(ellps='WGS84')
RULES=['none','radius','south','statute']
MINS=[5,10,15]


class Radio(Observer):
    def __init__(self,n):
        super().__init__(n)
        self.weights=np.zeros((n,2,len(MINS)))
        self.where=None

    def __call__(self,t,t1,a,p,h):
        if t1==10.5:
            self.where=p.copy()
        super().__call__(t,t1,a,p,h)
        if t>=10.5:
            return
        from sight_window import POINT,AXES,MOVE,interval
        aa=(POINT-a[:,None])*AXES+(t-10.5)*MOVE
        bb=(POINT-p[:,None])*AXES+(t1-10.5)*MOVE
        lo,hi=interval(*np.moveaxis(aa,-1,0),*np.moveaxis(bb-aa,-1,0),
                       h[:,0,None],h[:,1,None])
        left=60*((t-10.5)+lo*(t1-t))
        right=60*((t-10.5)+hi*(t1-t))
        for j,m in enumerate(MINS):
            self.weights[:,:,j]+=np.maximum(0,np.minimum(right,0)-np.maximum(left,-m))/m


def run(met,aim,n,seed,dt):
    raw=[]
    for i in range(19):
        sink=Radio(n)
        out,_,_,_,_=block(5.5+.1*i,n,aim,'updated',met,seed+i,dt,False,sink)
        x,y=sink.where.T
        lon=np.full_like(x,NAURU[0])
        lat=np.full_like(y,NAURU[1])
        z=G.inv(x,y,lon,lat)[2]/1852
        meridian=G.inv(lon,y,lon,lat)[2]/1852*np.sign(lat-y)
        assert np.max(np.abs(sink.weights[:,:,0]-sink.duration[:,:,1]/5))<1.e-8
        assert np.max(np.abs(sink.weights[:,:,2]-sink.duration[:,:,0]/15))<1.e-8
        assert np.all((0<=sink.weights)&(sink.weights<=1+1.e-8))
        raw.append((z,meridian,sink.instant,sink.weights,out[:,2]))
    d,b,seen,w,time=[np.concatenate(x) for x in zip(*raw)]
    on=(time>=18.7)&(time<=19.3)
    print('aim',aim,len(d),'dt',dt,'all exact sight counts / line-window weighted matches per million')
    for name,mask in zip(RULES,[d>=0,d>=60,b>=60,b>=60*1609.344/1852]):
        print(name,'instant',seen[mask].sum(axis=0).tolist(),
              'Ontario, steamer 5/10/15',np.round(w[mask&on].sum(axis=0)*1.e6/len(d),2).tolist(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--aim',type=int,nargs='+',default=[90,60,30])
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--dt',type=float,default=.1)
    p.add_argument('--seed',type=int,default=70002)
    cfg=p.parse_args()
    wind=Winds()
    for a in cfg.aim:
        run(wind,a,cfg.n,cfg.seed,cfg.dt)

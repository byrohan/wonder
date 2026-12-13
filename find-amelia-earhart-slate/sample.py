"""Complete six-hourly windows. All selections are made by origin and metadata."""
from pathlib import Path
import numpy as np
from drift_fetch import ROOT
from sea import H,BOXES,ROT


class Archive:
    def __init__(self):
        with np.load(ROOT/'region.npz') as f:
            self.xyz=(np.column_stack((f['lon'],f['lat'])).astype(float)-H)*60
            self.t=f['time'].astype('int64')
            self.status=f['drogue_status']
            self.ids=f['id'][f['row']].astype('int64')
            breaks=(np.diff(self.t)!=21600)|(np.diff(f['obs'])!=1)|(np.diff(f['row'])!=0)
            breaks|=self.status[1:]!=self.status[:-1]
            self.block=np.r_[0,breaks].cumsum()
            ok=(np.abs(f['err_lat'])<=.1)&(np.abs(f['err_lon'])<=.1)
            self.bad=np.r_[0,~ok].cumsum()
            self.depth=f['DrogueCenterDepth'][f['row']]
        self.month=self.t.astype('datetime64[s]').astype('datetime64[M]').astype(int)
        self.year=self.month//12+1970
        self.month=self.month%12+1

    def select(self,center,radius=90,hours=393,summer=True,drogue=1):
        n=int(np.ceil(hours/6))
        d2=np.sum((self.xyz-center)**2,axis=1)
        ix=np.flatnonzero((d2<=radius**2)&(self.status==drogue))
        ix=ix[ix<len(self.ids)-n]
        it=ix[(self.block[ix]==self.block[ix+n])&(self.bad[ix]==self.bad[ix+n+1])]
        if summer: it=it[(self.month[it]>=6)&(self.month[it]<=8)]
        return it

    def paths(self,ix,hours=393):
        n=int(np.ceil(hours/6))
        raw=self.xyz[ix[:,None]+np.arange(n+1)]
        return raw-raw[:,:1]


def weights(ids):
    unique,inverse,counts=np.unique(ids,return_inverse=True,return_counts=True)
    return 1./(counts[inverse]*len(unique))


def by_group(samples,ids):
    u,j,n=np.unique(ids,return_inverse=True,return_counts=True)
    out=np.zeros((len(u),)+samples.shape[1:])
    np.add.at(out,j,samples)
    return out/n.reshape((-1,)+(1,)*(samples.ndim-1))


CENTERS={k:np.array([s,b])@ROT for k,(s,b,h) in BOXES.items()}


if __name__=='__main__':
    z=Archive()
    print(len(z.t),'regional observations')
    for k,c in CENTERS.items():
        for drogue in (1,0):
            for hours in [48,393]:
                ix=z.select(c,drogue=drogue,hours=hours)
                print(k,drogue,hours,len(ix),len(np.unique(z.ids[ix])),len(np.unique(z.year[ix])))

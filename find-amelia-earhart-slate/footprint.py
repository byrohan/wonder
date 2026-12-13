"""Reconciling the Waitt mosaic support and the published gray footprint.

Measure nonwhite sample presence on a fixed UTM 1N lattice. Multiple file
contributions are overlaps, not necessarily different passes. This is for
noncommercial research only. Sources and licence in OPPOSITE.md.
"""
import argparse,time
import numpy as np
from waitt import inventory,ordered,ROOT
from raw import UTM
from sea import H,ROT
from ranking import Chart
from bottom import PICKS,SMALL

DIR=ROOT/'support'
LOW=np.array([464000.,10000.])
HIGH=np.array([542000.,178000.])


def axis(n,start,step,offset):
    first=int(np.ceil((start-.5-offset)/step))
    stop=int(np.ceil((start+n-.5-offset)/step))
    index=np.arange(first,stop)
    vals=np.floor(index*step+offset-start+.5).astype(int)
    assert vals.min()>=0 and vals.max()<n
    return slice(first,stop),vals


def build(count,step=10,phase=.5):
    cache=DIR/f'grid{count}_{step}_{phase:g}.npz'
    if cache.exists():
        with np.load(cache) as f:return f['hits']
    DIR.mkdir(exist_ok=True,parents=True)
    span=(HIGH-LOW)/step
    assert np.all(span==np.rint(span))
    a=np.zeros(tuple(span.astype(int)[::-1]),'uint8')
    tab=inventory()
    for i,key in enumerate(ordered()[:count]):
        tile=tab[key]
        im=tile.read()
        x0=tile.box[0]-LOW[0]
        y0=tile.box[3]-LOW[1]-len(im)+1
        sx,c=axis(im.shape[1],x0,step,step*phase)
        sy,r=axis(len(im),y0,step,step*phase)
        u=im[::-1][np.ix_(r,c)]
        a[sy,sx]+=u<255
        del im
        if i%20==19:print('sampling',key,i+1,flush=True)
    tmp=cache.with_suffix('.part.npz')
    np.savez_compressed(tmp,hits=a)
    tmp.replace(cache)
    return a


class Footprint:
    def __init__(self,count=100,step=10,phase=.5):
        self.grid=build(count,step,phase)
        self.step=step
        self.phase=phase
    def en(self,e,n):
        x,y=H[:,None]+np.array([e,n])/60
        a,b=UTM.transform(x-360,y)
        return self.xy(a,b)
    def xy(self,a,b):
        col,row=np.floor((np.array([a,b])-LOW[:,None])/self.step+.5-self.phase).astype(int)
        inside=(row>=0)&(row<len(self.grid))&(col>=0)&(col<self.grid.shape[1])
        out=np.zeros(len(col),'uint8')
        out[inside]=self.grid[row[inside],col[inside]]
        return out


def overall(fp,chart):
    # Count UTM mesh cells without double counting overlapped tiles.
    count=np.zeros((2,4),'int64')
    for start in range(0,len(fp.grid),160):
        a=fp.grid[start:start+160]
        r,c=np.nonzero(a)
        if not len(r):continue
        x,y=LOW[:,None]+(np.array([c,r+start])+fp.phase)*fp.step
        lon,lat=UTM.transform(x,y,direction='INVERSE')
        mark=chart.mask((lon+360-H[0])*60,(lat-H[1])*60)
        np.add.at(count,(mark.astype(int),np.minimum(a[r,c],3)),1)
    print('UTM grid projected sq NM at least once',round(float(count.sum()*(fp.step/1852)**2),3),
          'hits by chart and file multiplicity 1/2/3+',
          (count*(fp.step/1852)**2)[:,1:].round(3).tolist())
    print('share supported outside gray',round(float(count[0].sum()/count.sum()),6))


def grayloc(fp,c):
    # Count sample points per gray chart pixel. The calculation here and
    # the 10 m UTM calculation have different area measures and quadrature.
    y,x=np.nonzero(c.gray)
    res=np.zeros(4)
    f=(np.arange(12)+.5)/12-.5
    for dx in f:
        for dy in f:
            z=(x+dx+1j*(y+dy)-c.origin)/c.mult
            a=fp.en(z.real,-z.imag)
            res+=np.bincount(a.clip(max=3),minlength=4)
    res/=len(f)**2*abs(c.mult)**2
    print('chart sq NM, supports 0 1 2 3+',round(res.sum(),3),res.round(3).tolist())


def vicinity(fp,c):
    for key,pt in {**PICKS,**SMALL}.items():
        n=500
        u=(10 if key in PICKS else 5)*(2*(np.arange(n)+.5)/n-1)
        sb=pt+np.stack(np.meshgrid(u,u),-1).reshape(-1,2)
        en=sb@ROT
        support=fp.en(*en.T)
        marked=c.mask(*en.T)
        print(key,'gray support union 2+ files %',np.round(100*np.mean(
             np.stack([marked,support>0,(support>0)|marked,support>=2]),axis=1),4))


def sanity(fp,count):
    # For sample locations claimed by individual tiles verify inclusion
    # in the aggregate counts. Repeat after a WGS84 coordinate round trip.
    rng=np.random.default_rng(4513)
    tab=inventory()
    for key in ordered()[:count:11]:
        tile=tab[key]
        im=tile.read()
        e=rng.uniform(tile.box[0]+10,tile.box[1]-10,10000)
        n=rng.uniform(tile.box[2]+10,tile.box[3]-10,10000)
        x,y=LOW[:,None]+(np.floor((np.array([e,n])-LOW[:,None])/fp.step+.5-fp.phase)+fp.phase)*fp.step
        a=fp.xy(x,y)
        lon,lat=UTM.transform(x,y,direction='INVERSE')
        b=fp.en((lon+360-H[0])*60,(lat-H[1])*60)
        r=np.rint(tile.box[3]-y).astype(int)
        c=np.rint(x-tile.box[0]).astype(int)
        ok=im[r,c]<255
        assert np.all(a==b) and np.all(a[ok]>0)
    print('inclusion and coordinate checks passed')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=100)
    p.add_argument('--step',type=int,default=10)
    p.add_argument('--phase',type=float,default=.5)
    p.add_argument('--check',action='store_true')
    k=p.parse_args()
    f=Footprint(k.count,k.step,k.phase)
    ch=Chart()
    if k.check:sanity(f,k.count)
    overall(f,ch);vicinity(f,ch)
    if k.count==100:grayloc(f,ch)

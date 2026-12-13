"""Two checks: constant drift must recover R18, irregular paths vs a dense grid."""
import numpy as np
from shapely import contains_xy
from analogue import SITES, shares
from drifters import Window,Region
from gaps import MASKS, CLOCK, definition, evaluate, scenarios


def test_window(v):
    t=np.arange(25)*6.
    return Window(0,0,0,0,0,0,np.zeros(2),v*t[:,None],1,15.,0.,0.,"")


def grid(site,w,n=400):
    p,ref,flights=definition(site)
    xmin,ymin,xmax,ymax=p.bounds
    u=(np.arange(n)+.5)/n
    gx,gy=np.meshgrid(xmin+(xmax-xmin)*u,ymin+(ymax-ymin)*u)
    inside=contains_xy(p,gx,gy)
    x,y=gx[inside],gy[inside]
    seen=np.zeros((3,len(x)),bool)
    for k in flights:
        a,b=CLOCK[k]-ref
        ts=np.unique(np.r_[np.linspace(a,b,41), np.arange((np.floor(a/6)+1)*6,b,6)])
        dx,dy=w.offset((a+b)/2)
        seen[1]|=contains_xy(MASKS[k],x+dx,y+dy)
        throughout=np.ones_like(seen[1])
        for t in ts:
            d=w.offset(t)
            z=contains_xy(MASKS[k],x+d[0],y+d[1])
            throughout&=z
            seen[2]|=z
        seen[0]|=throughout
    return 100*seen.mean(axis=1)


def check():
    rng=np.random.default_rng(1937)
    for site in SITES:
        for name,v in scenarios().items():
            w=test_window(v)
            for margin in [0,3.]:
                a=shares(site,w,brackets=True,margin=margin)
                b=evaluate(site,v,margin=margin)
                np.testing.assert_allclose(a,b,atol=1e-6)
        print(site,"constant drift tests passed",flush=True)
        w=test_window(np.array([-.7,.5]))
        w.delta[1:]+=np.cumsum(rng.standard_normal((24,2))*2.,axis=0)
        a=shares(site,w,brackets=True)
        b=grid(site,w)
        print("bent path, polygon %",a.round(4),"grid %",b.round(4),flush=True)
        np.testing.assert_allclose(a,b,atol=.18)


if __name__=="__main__":
    check()
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--real",action="store_true")
    if parser.parse_args().real:
        reg=Region()
        for site in SITES:
            windows=[w for w in reg.select(site) if w.drogue and not w.reason]
            values=np.array([shares(site,w,brackets=True) for w in windows])
            for i in [np.argmax(values[:,1]),np.argmin(abs(values[:,1]-50))]:
                w=windows[i]
                approx=grid(site,w,n=400)
                print(site,w.uid,"percent polygon",values[i].round(4),"grid",approx.round(4),flush=True)
                np.testing.assert_allclose(values[i],approx,atol=.2)

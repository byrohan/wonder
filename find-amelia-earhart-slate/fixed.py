"""Polygon cross-check and attribution for historical constant drift vectors."""
from collections import defaultdict
import numpy as np
import shapely as sh
from shapely.affinity import translate
from set_drift import mean,OBS,FLAG,without
from sea import boxes,flights,SHIPS,T0,tracks,tiles
from replay import records,HORIZONS,evaluate

def velocity(rows):
    z=mean(rows)
    return np.array([z.imag,z.real])

V={'static':np.zeros(2),'print':.45*tracks.unit(314),
   'all16':velocity(OBS),'omit':velocity(without(FLAG))}


def contribution(v,daylight=True,r=7,phase=.5,margin=0.,delay=0.,resolution=96):
    groups=defaultdict(list)
    z=records(delay)
    if daylight:z=z[z[:,7]<len(HORIZONS)]
    # Group by UTC date for attribution. Split days by segment midpoint.
    t=(z[:,0,None]+z[:,1:3])*6
    xy=z[:,3:7].reshape(len(z),2,2)-t[...,None]*v
    segments=sh.linestrings(xy)
    region=sh.union_all(list(boxes().values())).envelope
    nearby=sh.dwithin(segments,region,r+1.)
    for row,seg in zip(z[nearby],segments[nearby]):
        groups[SHIPS[int(row[8])]+' '+str(int((T0+row[9])//24))].append(seg)
    areas={name:sh.union_all(lines).buffer(r,quad_segs=resolution) for name,lines in groups.items()}
    for key,(a,b,g) in flights().items():
        t=a+phase*(b-a)-delay
        if margin:g=g.buffer(margin)
        areas[key]=translate(g,*(-t*v))
    return areas


def pct(g):
    return np.array([100*g.intersection(b).area/b.area for b in boxes().values()])


def table():
    for k,v in V.items():
        print(k,v)
        g=contribution(v)
        for name,shape in g.items():
            n=pct(shape)
            if n.max()>.001:print(name,n.round(3))
        total=pct(sh.union_all(list(g.values())))
        print('union',total.round(4))
        high=pct(sh.union_all(list(contribution(v,resolution=256).values())))
        assert abs(high-total).max()<.004
        path=np.arange(0,397,6)[None,:,None]*v
        approx=np.array([100*evaluate(path,grid)[0,9] for grid in tiles(80)])
        print('80 per side max pp error',round(abs(approx-total).max(),4))
        assert max(abs(approx-total))<1.
    # 0 NM buffer means exact intersection with the tile. Measure approach
    # to the moving square rather than proximity to its moving centre.
    z=records()
    z=z[(z[:,8]==SHIPS.index('DRAYTON'))&(z[:,7]<len(HORIZONS))]
    t=(z[:,0,None]+z[:,1:3])*6
    for k in ['print','all16','omit']:
        xy=z[:,3:7].reshape(len(z),2,2)-t[...,None]*V[k]
        for name,b in list(boxes().items())[:2]:
            d=sh.distance(sh.linestrings(xy),b)
            print('Drayton',k,name,'closest',round(d.min(),3),'NM')
    import pymupdf
    from sources import fetch
    with pymupdf.open(fetch('weather.pdf')) as doc:
        for pg in doc:
            for s in pg.get_text().splitlines():
                if s.startswith(tuple(f'DRAYTON 19370716{h:02d}30' for h in range(3,7))):
                    print('weather p.',pg.number+1,s)
    for k in ['print','all16','omit']:
        for args in [dict(r=3),dict(r=10,margin=3),dict(daylight=False),dict(delay=2),
                     dict(phase=0),dict(phase=1),dict(margin=-3)]:
            print(k,args,pct(sh.union_all(list(contribution(V[k],**args).values()))).round(3))


if __name__=='__main__':
    table()

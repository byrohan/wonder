"""Stream native GA sonar pixels into run lengths on a common WGS84 lattice.

Each cell is sampled at its centre, using only the full-resolution band and
nearest-neighbour sampling (each pixel has a rectangular support). Store runs
of *absent* pixels. Memory scales with the number of transitions, not cell count.
"""
import argparse
from contextlib import ExitStack
from dataclasses import dataclass
import time

import numpy as np
import rasterio
from rasterio.windows import Window
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from fetch_sonar import NAMES, paths
from sources import DATA

@dataclass(frozen=True)
class Grid:
    # Bounds must include at least one row/column of background on all sides.
    rate: int = 25000
    west: float = 85.0
    north: float = -32.5
    span: float = 11.5
    height: float = 7.7
    shift: float = 0.0

    @property
    def w(self):
        return round(self.span*self.rate)

    @property
    def h(self):
        return round(self.height*self.rate)

    def x(self, cols):
        return self.west + (cols + .5 + self.shift)/self.rate

    def y(self, rows):
        return self.north - (rows + .5 + self.shift)/self.rate

    def areas(self):
        """m² per cell in each row. Integrate ellipsoidal surface element over latitude."""
        a=6378137.
        f=1/298.257223563
        e=np.sqrt(f*(2-f))
        u=np.sin(np.deg2rad(self.y(np.arange(self.h+1)-.5)))
        integral=.5*(u/(1-(e*u)**2)+np.arctanh(e*u)/e)
        return -np.diff(integral)*a*a*(1-e*e)*np.deg2rad(1/self.rate)

    def path(self):
        return DATA/f"runs-{self.rate}-{self.shift}.npz"

def native_valid(raw, name):
    # GA visualisation mosaics. Check distributions at outside corners as well
    # as TIFF metadata. Some overwrite empty pixels with zero or 256.
    if name=="dhj":
        return (raw!=0)&(raw!=256)
    return raw!=0

def pixel_indices(ds, grid):
    t=ds.transform
    assert ds.crs.to_epsg()==4326 and t.b==t.d==0 and ds.count==1
    x=np.floor((grid.x(np.arange(grid.w))-t.c)/t.a).astype(int)
    y=np.floor((grid.y(np.arange(grid.h))-t.f)/t.e).astype(int)
    return x,y

def read_layer(ds, name, xs, ys, out, bit):
    """OR one dataset into the appropriate bit for a strip."""
    r0,r1=np.searchsorted(ys,[0,ds.height])
    c0,c1=np.searchsorted(xs,[0,ds.width])
    if r1<=r0 or c1<=c0:
        return
    rows=ys[r0:r1]
    for left in range(c0,c1,8192):
        right=min(left+8192,c1)
        cols=xs[left:right]
        win=Window(cols[0],rows[0],cols[-1]-cols[0]+1,rows[-1]-rows[0]+1)
        z=ds.read(1,window=win)
        if not z.any():
            continue
        valid=native_valid(z,name)
        out[r0:r1,left:right] |= valid[np.ix_(rows-rows[0],cols-cols[0])].astype(np.uint8)*bit

def strips(grid, block=768):
    with rasterio.Env(GDAL_CACHEMAX=500_000_000), ExitStack() as stack:
        src=[stack.enter_context(rasterio.open(f)) for f in paths()]
        ind=[pixel_indices(ds,grid) for ds in src]
        for first in range(0,grid.h,block):
            last=min(first+block,grid.h)
            a=np.zeros((last-first,grid.w),np.uint8)
            for i,(ds,name,(xs,ys)) in enumerate(zip(src,NAMES,ind)):
                read_layer(ds,name,xs,ys[first:last],a,1<<i)
            yield first,a

def absent_runs(z, first=0):
    """Return half-open flattened start and stop arrays, split at every row."""
    nr,nc=z.shape
    if z[:,0].any() or z[:,-1].any():
        raise ValueError("No margin at edge")
    # One start/end at each line boundary plus a pair for each swath.
    valid=z.ravel()!=0
    transitions=np.flatnonzero(valid[1:]!=valid[:-1])+1
    if not len(transitions):
        base=np.arange(first,first+nr,dtype=np.int64)*nc
        return base,base+nc
    bounds=np.arange(0,(nr+1)*nc,nc,dtype=np.int64)
    starts=np.sort(np.r_[bounds[:-1],transitions[1::2]])+first*nc
    stops=np.sort(np.r_[bounds[1:],transitions[::2]])+first*nc
    return starts,stops

def scan(grid):
    starts,stops=[],[]
    sums=np.zeros(16)
    areas=grid.areas()
    t=time.monotonic()
    for n,(first,z) in enumerate(strips(grid)):
        if first==0:
            assert not z[0].any()
        if first+len(z)==grid.h:
            assert not z[-1].any()
        a,b=absent_runs(z,first)
        starts.append(a)
        stops.append(b)
        # Sum per-mask area using row-wise counts. Skip empty margins.
        for i,row in enumerate(z):
            if row.any():
                sums+=np.bincount(row,minlength=16)*areas[first+i]
            else:
                sums[0]+=grid.w*areas[first+i]
        if n%10==0:
            print(f"{100*first/grid.h:5.1f}%  {time.monotonic()-t:.1f}s  {sum(map(len,starts)):,} runs",flush=True)
    a,b=np.concatenate(starts),np.concatenate(stops)
    assert np.all(b>a)
    assert np.all((b-1)//grid.w==a//grid.w)
    unobserved=np.dot((b-a).astype(float),areas[a//grid.w])
    assert abs(unobserved-sums[0])<1
    np.savez_compressed(grid.path(),start=a,stop=b,km2=sums/1e6)
    print(f"Grid {grid}  {len(a):,} runs. Union {sums[1:].sum()/1e6:,.3f} km2")
    return a,b

def runs(grid):
    if not grid.path().exists():
        return scan(grid)
    with np.load(grid.path()) as f:
        return f["start"],f["stop"]

def links(start,stop,width,diagonals):
    """One edge per pair of overlapping intervals on neighbouring rows.

    The greater of the two left endpoints is inside the other interval,
    or exactly at its right endpoint if diagonal links are allowed.
    Search in both directions to include either order of endpoints.
    """
    for sign in (-1,1):
        for n in range(0,len(start),1_000_000):
            ix=np.arange(n,min(n+1_000_000,len(start)))
            q=start[ix]+sign*width
            j=np.searchsorted(start,q,side="right")-1
            ok=(j>=0)&(q<stop[-1])&(q<stop[j]+int(diagonals))
            # A start at column zero must not touch the prior row's right edge.
            ok &= start[j]//width==q//width
            if sign==1:
                ok &= start[j]!=q
            yield ix[ok].astype(np.int32),j[ok].astype(np.int32)

def components(start,stop,width,diagonals=True):
    a,b=map(np.concatenate,zip(*links(start,stop,width,diagonals)))
    graph=csr_matrix((np.ones(len(a),np.uint8),(a,b)),shape=(len(start),len(start)))
    del a,b
    _,label=connected_components(graph,directed=False)
    assert label[0]==0
    return label

def parse():
    p=argparse.ArgumentParser()
    p.add_argument("--rate",type=int,default=25000)
    p.add_argument("--shift",type=float,default=0.)
    a=p.parse_args()
    return Grid(rate=a.rate,shift=a.shift)

if __name__=="__main__":
    g=parse()
    a,b=runs(g)
    print("Runs",len(a))

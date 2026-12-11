"""Inspect top coarse detections in a finer XYZ product from the same survey.

Stream a Deflate64 archive without expanding 13 GB to disk. Only numeric
neighbourhoods around a small set of search peaks enter the local cache.
"""
import subprocess
import time
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from fetch import CACHE,download,catalog
from inventories import to_ll,to_utm,xy,nearest,gsi,nms,ukho
from echoes import extract_bs
from scan import run
import cv2

SURVEY='TC23_02'


def collect(source,frame,path):
    with ZipFile(source) as z:
        names=[n for n in z.namelist() if n.endswith('.txt')]
        assert len(names)==1 and names[0].startswith('BY_TC23_02_') and not set('*?[]')&set(names[0])
        size=z.getinfo(names[0]).file_size
    target=xy(frame)
    near=cKDTree(target)
    lon,lat=to_ll.transform(*target.T)
    # Conservative angular prefilter for 250 m neighbourhoods off Ireland.
    scale=np.array([60000.,105000.])
    rough=cKDTree(np.column_stack([lon,lat])*scale)
    n=read=0
    blocks=[]
    start=time.monotonic()
    with subprocess.Popen(['unzip','-p',str(source.absolute()),names[0]],
                          stdout=subprocess.PIPE) as proc:
        while True:
            data=proc.stdout.read(8*1024**2)
            if not data:
                break
            data+=proc.stdout.readline()
            read+=len(data)
            a=np.fromstring(data,sep=' ').reshape(-1,3)
            assert len(a)==data.count(b'\n')+(not data.endswith(b'\n'))
            if (n+len(a))//20000000!=n//20000000:
                print('million rows',round(n/1e6,2),'seconds',round(time.monotonic()-start),flush=True)
            n+=len(a)
            lo=a[:,:2].min(axis=0)
            hi=a[:,:2].max(axis=0)
            if not np.any((lon>lo[0]-.005)&(lon<hi[0]+.005)&(lat>lo[1]-.003)&(lat<hi[1]+.003)):
                continue
            a=a[rough.query(a[:,:2]*scale,distance_upper_bound=300)[0]<300]
            if len(a):
                X,Y=to_utm.transform(a[:,0],a[:,1])
                pts=np.column_stack([X,Y])
                d=near.query(pts)[0]
                blocks.append(np.column_stack([X,Y,a[:,2]])[d<=250])
        if proc.wait()!=0 or read!=size:
            raise ValueError('Incomplete decompression')
    data=np.vstack(blocks)
    print('total and retained rows',n,len(data))
    store={}
    for j,(x,y) in enumerate(target):
        local=data-[x,y,0]
        store[str(j)]=local[np.hypot(local[:,0],local[:,1])<200]
    np.savez_compressed(path,**store)


def extract(frame):
    path=CACHE/(SURVEY+'-xyz.npz')
    if not path.exists():
        source=download(catalog(),'XYZ_URL',SURVEY)
        collect(source,frame,path)
    return np.load(path)



def stats(xyz,bs):
    x,y,z=xyz.T
    d=np.hypot(x,y)
    ok=(d>=75)&(d<=150)
    A=np.column_stack([np.ones(len(x)),x,y])
    hp=A@np.linalg.lstsq(A[ok],z[ok],rcond=None)[0]-z
    near=d<50
    good=near&(hp>1.)
    p=xyz[good,:2]
    _,sides,_=cv2.minAreaRect(p.astype('f'))
    length=max(sides)+2
    width=min(sides)+2
    coords=np.arange(-90,91)*2.5
    dist=np.hypot(coords[:,None],coords)
    signal=[]
    for sign in [1,-1]:
        q=sign*bs
        target=q[dist<22]
        bg=q[(dist>=65)&(dist<=150)]
        signal.append(np.nanpercentile(target,98)-np.nanpercentile(bg,98))
    return dict(samples=len(z),length=length,width=width,aspect=length/width,
                low=hp[near].min(),peak=hp[near].max(),bright=signal[0],dark=signal[1])


def measure():
    frame=pd.read_csv(CACHE/(SURVEY+'.csv')).sort_values('score',ascending=False,
                kind='stable').head(20).reset_index(drop=True)
    patches=extract(frame)
    top=frame.head(5)
    bs=extract_bs(SURVEY,top)
    d=np.minimum.reduce([nearest(top,v)[0] for v in (gsi(),nms(),ukho())])
    rows=[]
    for i in range(len(top)):
        rows.append(dict(listed=bool(d[i]<100),**stats(patches[str(i)],bs[str(i)])))
    return pd.DataFrame(rows)


if __name__=='__main__':
    if not (CACHE/(SURVEY+'.csv')).exists():
        download(catalog(),'GRID_URL',SURVEY)
        run(SURVEY)
    print(measure().round(3).to_string(index=False))

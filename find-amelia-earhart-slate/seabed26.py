"""Contrast GEBCO_2026 Type Identifier and SRTM15+ V2.7 source IDs.

All areas are local chart approximations. No inference about exclusion of
an aircraft from any bathymetric sounding. Only the attribution flags of
two partly shared data compilations are being compared.
"""
import argparse,csv,hashlib,struct,zipfile
from pathlib import Path
from collections import Counter
from scipy.spatial import cKDTree
import numpy as np
from sources_map import coordinates,source,ROOT,H,ROT
from skyreport import coordinates as degree
from ranking import Chart
from focus import FROZEN
URL='https://dap.ceda.ac.uk/bodc/gebco/global/gebco_2026/type_identifier_grid/netcdf/gebco_2026_tid.zip?download=1'
SHA='6076ff5d0a1c8e9740b143be51e00a26e0ea8e813556fc86bc863f20d45ed993'
CHECK='f51883bedcc24eb5f47e9050786a36afd9159da4fad801ae7767bdc7453015aa'


def tid():
    dest=ROOT/'tid-howl-26.npy'
    if dest.is_file() and CHECK:
        g=np.load(dest)
        assert hashlib.sha256(g.tobytes()).hexdigest()==CHECK
        return g
    archive=source('tid26.zip',URL)
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==SHA
    # This specific classic netCDF has a signed byte array in row order.
    # Stream from ZIP and keep just four degrees of latitude to save disk.
    with zipfile.ZipFile(archive) as a,a.open('GEBCO_2026_TID.nc') as f:
        b=f.read(1043740)
        assert b[:4]==b'CDF\1' and struct.unpack_from('>II',b,6928)==(86400*43200,len(b))
        for pos,origin,count in [(5944,-90,43200),(6088,-180,86400)]:
            size,offset=struct.unpack_from('>II',b,pos)
            assert size==count*8
            np.testing.assert_allclose(np.frombuffer(b,'>f8',count,offset),origin+(np.arange(count)+.5)/240,atol=1.e-9,rtol=0)
        f.seek(len(b)+21480*86400)
        rows=np.frombuffer(f.read(984*86400),np.int8).reshape(984,86400)
        g=rows[:,240:1440].copy()
    sha=hashlib.sha256(g.tobytes()).hexdigest()
    if CHECK:assert sha==CHECK
    print('TID',g.shape,sha,Counter(g.ravel().tolist()))
    np.save(dest,g)
    return g


def support():
    # Same 15 arc-second cell centres in both compilations.
    xy,old,sid=coordinates()
    grid=tid()
    x,y=np.meshgrid(-179+(np.arange(1200)+.5)/240,-.5+(np.arange(984)+.5)/240)
    np.testing.assert_allclose(xy,np.c_[x.ravel(),y.ravel()],atol=1.e-7,rtol=0)
    sb=(xy+[360.,0.]-H)*60@ROT.T
    t=grid.ravel()
    direct=(t>=10)&(t<=17)
    assert direct.sum()>100 and np.sum(t==40)>100
    return sb,sid,t,direct


def analysis(path=None,points=None):
    sb,sid,t,direct=support()
    print('joint class and sourceID positive',Counter(zip(t.tolist(),(sid>0).tolist())))
    anysource=direct|(sid>0)
    # Require only TID 40, the satellite gravity prediction, AND SID zero.
    orphan=(t==40)&(sid==0)
    tree=cKDTree(sb[~orphan]);tree0=cKDTree(sb[anysource])
    a=Chart()
    shapes={k:(p,10,'square') for k,p in FROZEN.items()}
    shapes.update({'core':((20,28),6,'square'),'disk':((20,26),6,'disk'),
                   'inner':((20,28),5,'square')})
    if points:shapes.update(points)
    rows=[]
    for key,(pt,r,kind) in shapes.items():
        u=sb-pt
        ix=(abs(u).max(1)<r) if kind=='square' else ((u*u).sum(1)<=r*r)
        assert ix.sum()>0
        clear=tree.query(pt)[0]
        dist=tree0.query(pt)[0]
        v=(np.arange(-40*r,40*r+1)/40)
        z=np.stack(np.meshgrid(v,v),axis=-1).reshape(-1,2)
        edges=r-(abs(z).max(1) if kind=='square' else np.linalg.norm(z,axis=1))
        rad=np.minimum(edges,tree.query(z+pt)[0])
        best=int(rad.argmax())
        fill=a.mask(*((z[edges>0]+pt)@ROT).T)
        c=(t[ix]==40).sum()
        row=[key,*pt,r,kind,*degree(np.array(pt)),int(ix.sum()),(sid[ix]>0).sum(),direct[ix].sum(),
             (t[ix]==11).sum(),c,int(orphan[ix].sum()),orphan[ix].mean(),fill.mean(),dist,clear,
             rad[best],*(pt+z[best])]
        print(key,'TID',Counter(t[ix].tolist()),'SID',(sid[ix]>0).sum(),'joint blank %, gray %, nearest, radius, sb',
              np.round(np.r_[100*orphan[ix].mean(),100*fill.mean(),dist,clear,rad[best],pt+z[best]],3),flush=True)
        rows.append(row)
    if path:
        with open(path,'w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['name','s','b','halfSideOrRadius','shape','lat','lon','total','sidPositive','direct','multibeam','gravity',
                        'jointGap','fractionGap','gray','nearestDirectOrID','nearestNonGap','gapRadius','gapS','gapB'])
            w.writerows(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    args=p.parse_args()
    analysis(args.csv)

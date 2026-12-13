"""Check public NA114 EM302 observations inside the R385 chart disagreement.

Independent implementation of the R248/R249 positioning steps. The
sonar archive is for bathymetry. No detection sensitivity is presumed.
"""
import numpy as np
from pathlib import Path
import gzip,struct,hashlib,subprocess,argparse,csv,datetime
from scipy.spatial import cKDTree
import shapely as sh
from rim_boundary import compute,alternate
from chart_scale import REF,ROT,EARTH
from gaps26 import raster,H

ROOT=Path('sources/rim')
BASE='https://data.ngdc.noaa.gov/platforms/ocean/ships/nautilus/NA114/multibeam/data/version1/MB/em302/'
TIMES={105:'071005',106:'081005',107:'081142',108:'091136'}
HASH={
    105:"a32f0ee3f324165d45c9133308defae64f1cd5e87cd855220b9f104e33040cf9",
    106:"b6054a1303e805512b01a984a045c87d1b6a451cbca63304eea6b92af128ec59",
    107:"4e3f44a4aeb926ca083de0ebc68fe06fbc4fa96434440430ef13aff97c2b0b85",
    108:"c747200bcfc417d196e1f55282cf7aa42d8aff9213f605524c08519468e47bbc",
}
X=np.dtype([('down','<f4'),('right','<f4'),('forward','<f4'),('duration','<u2'),
            ('quality','u1'),('incidence','i1'),('flag','u1'),('clean','i1'),('amplitude','<i2')])
assert X.itemsize==20

def source(index):
    name=f'{index:04d}_20190905_{TIMES[index]}_Nautilus.all.mb58.gz'
    ROOT.mkdir(exist_ok=True,parents=True)
    p=ROOT/name
    if not p.exists():
        temp=p.with_suffix('.partial')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','--retry','2','--max-time','360',
                         '--max-filesize','38000000','-fsSL','-o',str(temp),BASE+name],check=True)
        assert hashlib.sha256(temp.read_bytes()).hexdigest()==HASH[index]
        temp.replace(p)
    digest=hashlib.sha256(p.read_bytes()).hexdigest()
    print(index,digest,flush=True)
    assert digest==HASH[index]
    return p


def parse(path):
    nav=[];sound=[];systems=set()
    with gzip.open(path,'rb') as f:
        while size:=f.read(4):
            length=struct.unpack('<I',size)[0]
            assert 16<=length<=5000000
            a=f.read(length)
            assert len(a)==length and a[0]==2 and a[-3]==3
            if a[1] not in (80,88):continue
            assert sum(a[1:-3])%65536==int.from_bytes(a[-2:],'little')
            model,date,t,cnt=struct.unpack_from('<HIIH',a,2)
            assert model==302 and date==20190905
            if a[1]==80:
                if a[32]&128:
                    lat,lon=struct.unpack_from('<ii',a,16)
                    nav.append([t,lon/1.e7,lat/2.e7]);systems.add(a[32]&3)
                continue
            h,_,draft,n,nvalid=struct.unpack_from('<HHfHH',a,16)
            assert length==40+n*X.itemsize
            x=np.frombuffer(a,X,offset=36,count=n)
            valid=(x['flag']&128)==0
            assert valid.sum()==nvalid
            take=x[valid&(x['clean']>=0)&(x['down']>0)]
            sound.append((t,cnt,h*.01,draft,take))
    assert len(systems)==1
    return np.array(nav).T,sound


def locate(i):
    (time,lon,lat),sound=parse(source(i))
    assert np.all(np.diff(time)>=0)
    records=[];outside=0
    for t,cnt,h,draft,x in sound:
        j=np.searchsorted(time,t,side='right')
        if j==0 or j>=len(time):
            outside+=1
            continue
        assert time[j]-time[j-1]<=3000
        l=np.full(len(x),np.interp(t,time,lon))
        b=np.full(len(x),np.interp(t,time,lat))
        starboard,along=x['right'].astype(float),x['forward'].astype(float)
        az=h+np.rad2deg(np.arctan2(starboard,along))
        east,north,_=EARTH.fwd(l,b,az,np.hypot(starboard,along))
        records.append(np.column_stack([east,north,x['down'].astype(float)+draft,
                                        np.full(len(x),t),np.full(len(x),cnt),np.full(len(x),i)]))
    z=np.concatenate(records)
    assert np.isfinite(z).all()
    if i in [107,108]:assert len(z)=={107:133102,108:117500}[i]
    print('file',i,'active nav, XYZ, omitted, rows',len(time),len(sound),outside,len(z),flush=True)
    return z

def local(ll):
    az,_,d=EARTH.inv(np.full(len(ll),REF[0]),np.full(len(ll),REF[1]),*ll.T)
    return np.stack([np.sin(np.deg2rad(az)),np.cos(np.deg2rad(az))],1)@ROT.T*(d[:,None]/1852.)

def stamp(t):
    return str(datetime.timedelta(milliseconds=int(t)))

def measure(ids,key='R385'):
    box,change,_=compute(key)
    z=np.concatenate([locate(i) for i in ids])
    sb=local(z[:,:2]);tree=cKDTree(sb*1852.)
    data=[]
    mask,x,y,step=raster(3600)
    nx=(x>-55)&(x<-30);ny=(y>55)&(y<80)
    pts=np.stack(np.meshgrid(x[nx],y[ny]),-1).reshape(-1,2)
    cs=local(H-[360.,0.]+pts/60.)
    cc=mask[np.ix_(ny,nx)].reshape(-1)>0
    for k,poly in [(key,box),('change',change),('remainder',box.difference(change)),('alternate',alternate(change))]:
        use=sh.contains_xy(poly,*sb.T)
        good=sh.contains_xy(poly,*cs.T)
        assert abs(good.sum()*step**2-poly.area)<.5
        dist=tree.query(cs[good]*1852.)[0];col=cc[good]
        print(k,'area',poly.area,'NOAA',col.mean(),'within 50/100/200/500 m of row',
              np.round([(dist<=r).mean() for r in [50,100,200,500]],5),
              'colour and within 100',((dist<=100)&col).mean(),'median distances',
              np.median(dist[col]) if col.any() else '-',np.median(dist[~col]) if (~col).any() else '-',flush=True)
        for i in [*ids,0]:
            a=z[use&(z[:,5]==i)] if i else z[use]
            if not len(a):
                if not i:
                    data.append([k,0,0,0,*(['']*7),poly.area,col.mean(),
                                 *[(dist<=r).mean() for r in [50,100,200,500]],
                                 ((dist<=100)&col).mean(),np.median(dist)])
                continue
            ps=np.unique(a[:,[3,5]],axis=0)
            stats=np.percentile(a[:,2],[0,5,50,95,100])
            row=[k,i,len(a),len(ps),stamp(ps[:,0].min()),stamp(ps[:,0].max()),*stats]
            row+=['']*8 if i else [poly.area,col.mean(),*[(dist<=r).mean() for r in [50,100,200,500]],
                                       ((dist<=100)&col).mean(),np.median(dist)]
            data.append(row)
            print(k,i,len(a),len(ps),row[4:6],np.round(stats,2))
    return data

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('files',type=int,nargs='*')
    p.add_argument('--out')
    p.add_argument('--window',choices=['R385','R389'],default='R385')
    a=p.parse_args()
    rows=measure(a.files or list(TIMES),a.window)
    if a.out:
        with open(a.out+'.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow('region file samples pingTimes startUTC lastUTC minDepth p05 median p95 maxDepth area color d50 d100 d200 d500 color100 medianDistance'.split())
            w.writerows(rows)

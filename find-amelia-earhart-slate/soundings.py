"""Wind profiles from four central Pacific stations, NOAA NCEI IGRA v2.2.

Keep measured winds at reported levels. Restrict to data through 2015.
Archive ZIPs at active stations change. Check canonical numeric subsets.
"""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import numpy as np
import subprocess
from datetime import datetime,timedelta

from sea import ROT

DIR=Path('sources/aloft')
BASE='https://www.ncei.noaa.gov/pub/data/igra/data/data-por/'
IDS={'Kanton':'KRM00091701','Nauru':'NRM00091532','Tarawa':'KRM00091610','Funafuti':'TVM00091643'}
LEVELS=np.array([0,304.8,609.6,2438.4])
EPOCH=datetime(1900,1,1)


def archive(site):
    name=IDS[site]
    p=DIR/(name+'.zip')
    DIR.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        tmp=p.with_suffix('.part')
        subprocess.run(['curl','-fsSL','--proto','=https','--proto-redir','=https',
            '--retry','2','--retry-delay','10','--max-time','200','--max-filesize','75000000',
            BASE+name+'-data.txt.zip','-o',str(tmp)],check=True)
        tmp.replace(p)
    return p


def iterate(site):
    with ZipFile(archive(site)) as z:
        k=z.getinfo(IDS[site]+'-data.txt')
        assert k.file_size<210000000
        with z.open(k) as f:
            for row in f:
                assert row.startswith(b'#')
                yr,mo,dy,hr,rt,n=map(int,row.split()[1:7])
                t=[next(f) for i in range(n)]
                if yr>2015:continue
                # Both nominal and release hours. Assign a near-midnight
                # launch to the date closest to its nominal time if given.
                if hr==99 and rt==9999:continue
                release=rt//100+(0 if rt%100==99 else rt%100/60)
                h=hr if rt==9999 else release
                if hr!=99 and h-hr>12:h-=24.
                if hr!=99 and h-hr< -12:h+=24.
                if not -6<=h<=30:continue
                stamp=datetime(yr,mo,dy)+timedelta(hours=h)
                hh=int(round((stamp-EPOCH).total_seconds()/60.))
                u=np.full((4,6),-9999,dtype=int)
                diff=np.full(4,np.inf)
                pair=np.full((2,6),-9999,dtype=int)
                span=[np.inf,np.inf]
                for a in t:
                    alt=int(a[16:21])
                    if alt>3000:continue
                    d=int(a[40:45]);v=int(a[46:51])
                    if not (0<=v<=450 and (0<=d<=360 or v==0)):continue
                    if v==0:d=0
                    surf=a[1:2]==b'1'
                    if not surf and alt<80:continue
                    if not surf:
                        side=int(alt>LEVELS[1])
                        if abs(alt-LEVELS[1])<span[side]:
                            span[side]=abs(alt-LEVELS[1])
                            pair[side]=[alt,d,v,int(a[9:15]),int(a[:2]),int(a[3:8])]
                    if surf:j=0
                    elif alt<450:j=1
                    elif alt<1200:j=2
                    else:j=3
                    gap=0. if surf else abs(alt-LEVELS[j])
                    if gap<diff[j]:
                        diff[j]=gap
                        u[j]=[alt,d,v,int(a[9:15]),int(a[:2]),int(a[3:8])]
                yield [hh,hr,rt,yr,mo,dy,*u.flatten(),*pair.flatten()]


def load(site):
    f=DIR/(site+'6.npy')
    if not f.exists():
        data=np.array(list(iterate(site)),dtype='<i4')
        np.save(f,data)
    a=np.load(f,allow_pickle=False)
    sig=sha256(a.astype('<i4').tobytes()).hexdigest()
    k=Path('soundings.sha256')
    if k.exists():
        check={s.split()[1]:s.split()[0] for s in k.read_text().splitlines()}
        if check.get(site)!=sig:raise ValueError('IGRA subset changed at '+site+' '+sig)
    return a,sig


def values(a):
    p=a[:,6:].reshape(len(a),6,6)
    az=np.deg2rad(p[:,:,1])
    g=np.stack([-np.sin(az),-np.cos(az)],axis=-1)
    en=g*p[:,:,2,None]*(.1*3600/1852)
    en[p[:,:,2]<0]=np.nan
    return p,en


def describe(site):
    a,s=load(site)
    p,en=values(a)
    sb=en@ROT.T
    print(s,site)
    print('soundings',len(a),'years',a[:,3].min(),a[:,3].max())
    ok=np.isfinite(sb[:,:,1])
    for cut in [25,60,100]:
        mark=ok[:,0]&ok[:,1]&(abs(p[:,1,0]-304.8)<=cut)
        print(' +surface',cut,int(mark.sum()),'also 2000 and 8000 ft',
              [int((mark&(abs(p[:,j,0]-LEVELS[j])<=k)).sum()) for j,k in [(2,90),(3,230)]])
        if cut==60 and mark.sum():
            print('launch UTC counts',np.bincount((a[mark,0]//60)%24,minlength=24).tolist())
            print('decades',np.unique(a[mark,3]//10,return_counts=True))
            near=mark&(np.linalg.norm(en[:,0]-[-7.,0.],axis=1)<=3.)
            if near.sum():print('near E7',int(near.sum()),'s,b median sd',np.median(sb[near,1],axis=0).round(2),np.std(sb[near,1],axis=0).round(2))
            delta=np.diff(np.sort(a[mark,0]))/60.
            print('subdaily pairs',[(x,int(((delta>x-.6)&(delta<x+.6)).sum())) for x in (3,4,5,6,12)])


if __name__=='__main__':
    for place in IDS:describe(place)

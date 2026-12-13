"""Separate parser for the two 2009 SJ0901 records in R318.

Michael Dessner, Dominique Rissolo, Theodore Waitt. MGDS 14326.
Research only, CC BY-NC-SA 3.0 US. No navigational use. See waitt.py.
"""
from pathlib import Path
import hashlib,gzip,tarfile,struct,time
import numpy as np
from scipy.ndimage import gaussian_filter
from pyproj import Transformer
from waitt import API,grab

ROOT=Path('sources/raw')
FILES={
354657:('DATA0000563','2a2df33e61199feba9a2ad356df0a5ce8ccfad8d6d1d141ace40f7c6364baa81',95294,4895),
354920:('DATA0000701','41933a302f3747a73530ca6506a0bd1ade8d585829dc432b27fefb57c149818b',92450,3063)}
UTM=Transformer.from_crs(4326,32601,always_xy=True)


def acquire(uid):
    name,sha,*_=FILES[uid]
    path=ROOT/f'{uid}.tar'
    if not path.exists():
        ROOT.mkdir(exist_ok=True,parents=True)
        temp=path.with_suffix('.part')
        grab(temp,API,70000000,f'purpose=Research&client=DataLink&force_download=1&data_uids={uid}')
        temp.replace(path)
    with tarfile.open(path,mode='r:') as f:
        m=f.getmember(f'MGDS_Download/SJ0901/{name}.jsf.gz')
        assert m.isfile() and m.size<70000000
        buf=f.extractfile(m).read()
        assert hashlib.sha256(buf).hexdigest()==sha
        assert b'14326' in f.extractfile('MGDS_Download/README.txt').read()
    return gzip.decompress(buf)


class Line:
    def __init__(self,uid,channel=1):
        self.uid=uid
        b=acquire(uid)
        i=0; rows=[]; data=[]
        while i<len(b):
            magic,rev,kind,sub,ch,size=struct.unpack_from('<HBxHxBB3xI',b,i)
            assert magic==0x1601 and rev in (8,10)
            i+=16
            if kind==80 and sub==20 and ch==channel:
                assert rev==10
                def at(k,code='H'):
                    return struct.unpack_from('<'+code,b,i+k)[0]
                n=at(114)
                assert size==240+2*n and n==10056 and at(16)==0
                assert at(4,'I')==0 and at(34)==0 and at(88)==2 and at(220)==1
                rows.append([at(8,'I'),at(200,'I')*.001,at(80,'i')/600000,at(84,'i')/600000,
                             at(136,'i')*.001,at(144,'i')*.001,at(116,'I')*1.e-9,at(172)/100.,
                             at(174,'h')*180/32768,at(176,'h')*180/32768,at(194)*.1*1852/3600,
                             at(168,'h'),at(30)])
                data.append(np.frombuffer(b,'<u2',n,i+240))
            i+=size
        assert i==len(b)
        (self.ping,self.t,lon,lat,self.depth,self.alt,self.interval,self.heading,
         self.pitch,self.roll,self.speed,self.power,self.flags)=np.array(rows).T
        self.a=np.ldexp(np.asarray(data,dtype=float),-self.power.astype(int)[:,None])
        self.xy=np.array(UTM.transform(lon,lat)).T
        self.ip=(None if FILES[uid][2] is None else int(np.flatnonzero(self.ping==FILES[uid][2])[0]))
        self.isamp=FILES[uid][3]
        assert np.all(np.diff(self.ping)==1) and min(np.diff(self.t))>0 and np.ptp(self.interval)==0
        assert np.isclose(self.interval[0]*1.e9,79679)
        self.dx=self.interval[0]*750

    def spacing(self,half):
        keep=slice(self.ip-half,self.ip+half+1)
        xy=self.xy[keep]
        t=self.t[keep]
        v=np.polyfit(t-t.mean(),xy,1)[0]
        u=np.polyfit(np.arange(len(t)),xy,1)[0]
        dt=np.polyfit(np.arange(len(t)),t,1)[0]
        return [np.linalg.norm(u),dt*np.median(self.speed[keep]),np.linalg.norm(v),dt,
                np.degrees(np.arctan2(*u))%360,np.mean(self.heading[keep]),np.mean(self.alt[keep])]

    def inspect(self):
        p,s=self.ip,self.isamp
        print('uid',self.uid,'shape',self.a.shape,'flags',np.unique(self.flags),'slant step',self.dx)
        print('peak',p,s,'slant m',round(s*self.dx,2),'pitch roll alt depth',
              np.round([self.pitch[p],self.roll[p],self.alt[p],self.depth[p]],2))
        for half in [10,20,40]:
            print('local half',half,'step via fix, speed, m/s, dt, course, heading, alt',
                  np.round(self.spacing(half),4))
        a=self.a[p-36:p+37,s-650:s+650]
        x=gaussian_filter(a,(.7,8))
        m=np.unravel_index(x.argmax(),x.shape)
        print('peak location relative to published',m[0]-36,m[1]-650,
              'dB / box median',round(20*np.log10(x.max()/np.median(x)),2))
        r=self.a[:,s-320:s+112]
        def val(j):
            z=r[j-2:j+3]
            return 20*np.log10(z[:,352:].mean()/z[:,:240].mean())
        controls=[val(j) for j in range(5,len(r)-4,5) if abs(j-p)>20]
        print('R319 shadow',round(val(p),2),'below',sum(controls<=val(p)),'of',len(controls))


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--research',action='store_true',required=True)
    p.parse_args()
    for i,key in enumerate(FILES):
        if i and not (ROOT/f'{key}.tar').exists():time.sleep(45)
        Line(key).inspect()

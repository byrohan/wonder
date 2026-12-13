"""Check the raw extent of a reflector on two opposite port records.

Assumes nominal boresight perpendicular to vehicle forward and a flat
floor. Effects of finite beam width and scattering height remain unresolved.
"""
import argparse
import numpy as np
from twins import register,line
from sweep import Motion,peak,project
from bothsides import test

SELECT=[(355606,87957,5962),(355625,124685,2171)]


def surface(x,m,ii,jj,port=True,level=0.,c=None):
    speed,alt,depth,pitch,roll,heading,sound=m.T
    # In map east and north. Forward and right in the horizontal plane.
    theta=np.deg2rad(heading)
    front=np.column_stack([np.sin(theta),np.cos(theta)])
    side=np.column_stack([np.cos(theta),-np.sin(theta)])
    step=front*speed[:,None]
    travel=np.vstack([np.zeros(2),np.cumsum((step[:-1]+step[1:])*.5*np.diff(x.t)[:,None],0)])
    travel-=travel[x.ip]
    depth_below=alt[ii]-level
    slant=(sound[ii] if c is None else c)*x.interval[ii]*jj*.5
    along=depth_below*np.tan(np.radians(pitch[ii]))
    beside=np.sqrt(slant**2-depth_below**2-along**2)*(-1 if port else 1)
    offset=front[ii]*along[:,None]+side[ii]*beside[:,None]
    np.testing.assert_allclose(np.sum(offset**2,1)+depth_below**2,slant**2,rtol=1.e-9)
    np.testing.assert_allclose((offset*front[ii]).sum(1),along,atol=1.e-9)
    a=np.deg2rad(np.median(heading[x.ip-20:x.ip+21]))
    b=np.array([[np.sin(a),np.cos(a)],[np.cos(a),-np.sin(a)]])
    coords=(travel[ii]+offset)@b
    if not port:
        ref=project(x,m,ii,jj,speed=c,height=level)
        np.testing.assert_allclose(coords,ref[:,1:3],atol=1.e-8)
    return np.column_stack([(travel[ii]@b)[:,0],coords,slant])


def study(uid,ping,sample):
    x=line(uid)
    x.ip=int(np.flatnonzero(x.ping==ping)[0]);x.isamp=sample
    mo=Motion(x)
    rows=dict(mo.modes())
    print('trace',uid,ping,sample,'time, heading, pitch, alt, fitted lag',
          np.round([x.t[x.ip],x.heading[x.ip],x.pitch[x.ip],x.alt[x.ip],mo.lag],3))
    for db in [9,12,15,18]:
        ii,jj=peak(x,db,iq=1)
        surface(x,rows['fit'],ii,jj,False)
        print('dB',db,'pings',int(x.ping[ii.min()]),int(x.ping[ii.max()]),
              'n',len(np.unique(ii)),'samples',len(ii))
        for label in ['fit','trace','receipt']:
            sen=rows[label]
            z=surface(x,sen,ii,jj)
            variants=[np.ptp(surface(x,sen,ii,jj,level=h,c=c)[:,1])
                      for c in [1500.,1538.,1550.] for h in [-3.,0.,3.]]
            print(label,'along vehicle, along beam, transverse beam, slant',
                  np.ptp(z,axis=0).round(3),'sensitivity',
                  np.round([min(variants),max(variants)],3))
    for count in [3,5,7]:
        for width in [48,80,112]:
            test(x,x.ip,sample,count,width)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--research',required=True,action='store_true')
    p.parse_args()
    register()
    for key in SELECT:study(*key)

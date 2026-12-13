"""Controls and assumptions behind interpreting one strong return."""
import numpy as np
from sweep import Motion,project,peak
from raw import FILES,Line


def experiment(a):
    m=Motion(a)
    mode=dict(m.modes())
    p=a.ip
    for label in ['trace','fit','receipt']:
        records=mode[label]
        print(a.uid,label,'attitude on first and last strong ping')
        ii,jj=peak(a,12,iq=1)
        print('heading,pitch,speed',np.round(records[[ii.min(),ii.max()]][:,[5,3,0]],3).tolist())
        print('speed of sound 1500, 1538 or 1550, bottom rise -3, 0 or 3 m, range of lengths')
        cases=[np.ptp(project(a,records,ii,jj,speed=v,height=h)[:,1]) for v in (1500,1538,1550)
               for h in (-3,0,3)]
        print(np.round([min(cases),max(cases)],3))
        # Controls keep slant sample, number of pings, thresholded footprint.
        # They test how often a similarly long vehicle leg has similar pointing
        # compression. They are not tests of reflector abundance.
        def leg(start):
            j=ii-ii.min()+start
            w=project(a,records,j,jj)
            d=np.ptp(w,axis=0)
            return np.array([d[0],d[1],d[1]/d[0]])
        ref=leg(ii.min())
        controls=np.array([leg(j) for j in range(10,len(a.t)-np.ptp(ii)-10,np.ptp(ii)+1)
                           if abs(j-ii.min())>20])
        print('vehicle, adjusted span m, ratio',np.round(ref,3),
              'ratio <= reference',sum(controls[:,2]<=ref[2]),len(controls),
              'p10 p50 p90 ratio',np.percentile(controls[:,2],[10,50,90]).round(3))
        if label=='fit':
            dense=np.array([leg(j) for j in range(10,len(a.t)-np.ptp(ii)-10) if abs(j-ii.min())>20])
            print('sliding <= reference',sum(dense[:,2]<=ref[2]),len(dense),'min',round(dense[:,2].min(),4))
            u=np.arange(ii.min(),ii.max()+1)
            print('fit centre trajectory, in m from peak ping')
            z=project(a,records,u,np.full_like(u,a.isamp))
            print(np.round(z[:,:2]-z[p-u[0],:2],3).tolist())
            # Explicit vector check. In a local along/right/up basis the
            # vector from vehicle to the model bottom at that slant distance
            # must be normal to the forward axis of the vehicle.
            angle=np.radians(records[u,5]-np.median(records[p-20:p+21,5]))
            pit=np.radians(records[u,3])
            f=np.c_[np.cos(pit)*np.cos(angle),np.cos(pit)*np.sin(angle),np.sin(pit)]
            h=records[u,1]
            e=np.c_[np.cos(angle),np.sin(angle)]
            velocity=records[u,0,None]*e
            d=.5*(velocity[:-1]+velocity[1:])*np.diff(a.t[u])[:,None]
            c=np.vstack([[0.,0.],d.cumsum(axis=0)])
            v=np.c_[z[:,1:3]-(c-c[p-u[0]]),-h]
            np.testing.assert_allclose(np.sum(v*f,axis=1),0.,atol=1.e-9)
            np.testing.assert_allclose(np.linalg.norm(v,axis=1),z[:,3],atol=1.e-9)
    print('connected support with several smoothing scales, fitted attitude')
    for sd in ((.35,3),(.55,5),(.7,8),(1.,9)):
        for lv in (9.,12.,15.,18.):
            ii,jj=peak(a,lv,sd,iq=1)
            w=project(a,mode['fit'],ii,jj)
            print(sd,int(lv),len(np.unique(ii)),np.ptp(w,axis=0).round(2))


if __name__=='__main__':
    for uid in FILES:experiment(Line(uid))

import unittest
from datetime import date,timedelta
import numpy as np
from passage import FIRST,simulate,origins,METRICS,GEOD

class PassageTests(unittest.TestCase):
    def setUp(self):
        self.c=np.zeros((4,208,304,2),dtype=np.int16)
        self.w=np.zeros((16,34,62,2),dtype=np.float32)
        self.y=np.linspace(-60,2.9,34)

    def run_one(self,p,m='current0',walk=0,step=6,subnoise=1):
        return simulate(p,FIRST+timedelta(days=1),m,1,step,walk,
                        arrays=(self.c,self.w,self.y),subnoise=subnoise)

    def test_units_and_hour(self):
        self.c[...,0]=100
        z=self.run_one([[90.,-35.]])
        self.assertAlmostEqual(GEOD.inv(90.,-35.,*z[0,:2])[2],8640.,delta=.01)
        self.c[0,...,0]=0
        self.c[1,...,0]=100
        self.c[2,...,0]=200
        z=self.run_one([[90.,-35.]])
        self.assertAlmostEqual(GEOD.inv(90.,-35.,*z[0,:2])[2],8640.+117.,delta=.01)

    def test_leeway_and_direction(self):
        self.w[...,0]=10.
        z=self.run_one([[90.,-35.]],'left20z0')
        az,_,d=GEOD.inv(90.,-35.,*z[0,:2])
        self.assertAlmostEqual(az,70.,delta=.1)
        self.assertAlmostEqual(d,.22*86400.,delta=.02)

    def test_reference_slip(self):
        self.w[...,0]=10.
        corr=-.006689-.002251j
        target=.22*np.exp(1j*np.deg2rad(10.))+corr*10
        z=simulate([[90.,-35.]],FIRST+timedelta(days=1),'left10z0',1,6,0,
                   arrays=(self.c,self.w,self.y),slip=corr)
        az,_,dist=GEOD.inv(90.,-35.,*z[0,:2])
        self.assertAlmostEqual(az,90-np.angle(target,deg=True),delta=.1)
        self.assertAlmostEqual(dist,abs(target)*86400,delta=.05)

    def test_strict_mask_and_edges(self):
        self.c[:,20,50,1]=32767
        q=self.run_one([[52.7,-48.8],[115.9,-47.],[90.,-41.]])
        self.assertEqual(q[:,3].tolist(),[2,1,0])
        self.assertEqual(q[:,2].tolist(),[0.,0.,1.])

    def test_hit(self):
        q=self.run_one([[55.53,-21.12],[55.53,-20.5],[55.53,-16.12]])
        self.assertEqual(q[:,6].tolist(),[.25,-1.,-1.])
        self.assertEqual(q[:,9].tolist(),[1.,1.,-1.])
        self.assertEqual(q[:,17].tolist(),[-1.,-1.,1.])

    def test_noise(self):
        p=np.tile([90.,-35.],(10000,1))
        z=self.run_one(p,walk=9.26,subnoise=2)
        w=self.run_one(p,walk=9.26,step=3)
        d=GEOD.inv(*p.T,*z[:,:2].T)[2]
        self.assertAlmostEqual(np.sqrt(np.mean(d*d)),9260,delta=150)
        self.assertLess(np.median(GEOD.inv(*w[:,:2].T,*z[:,:2].T)[2]),4.)

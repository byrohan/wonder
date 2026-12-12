import unittest
import numpy as np
from transport import Field,integrate,displacement,distance

class TransportTests(unittest.TestCase):
    def test_constant(self):
        p=np.array([[91.,-35.],[95.,-33.]])
        vel=lambda x,t:np.ones_like(x)*[.1,0]
        q=integrate(vel,p,0,24)
        self.assertTrue(np.allclose(distance(p,q),8.64,atol=.001))
        self.assertTrue(np.allclose(integrate(vel,q,24,0),p,atol=1e-10))

    def test_midpoint(self):
        def ramp(x,t):
            return np.broadcast_to([0.,t/24],x.shape)
        p=np.array([[91.,-35.]])
        q=integrate(ramp,p,0,24)
        self.assertAlmostEqual(float(displacement(p,q)[0,1]),43.2,places=4)

    def test_dispersion(self):
        p=np.tile([91.,-35.],(10000,1))
        q=integrate(lambda x,t:np.zeros_like(x),p,0,24,walk_km=9.26,rng=np.random.default_rng(370))
        rms=np.sqrt(np.mean(distance(p,q)**2))
        self.assertLess(abs(rms-9.26),.2)

    def test_pairing(self):
        from selection import matched_weights,tv
        a={'scene':np.repeat([1,2,3],[3,2,1])}
        w=np.array([0.,.5,0.,.5,0.,0.])
        control=matched_weights(a,w)
        self.assertTrue(np.allclose(control,[1/6]*3+[.25,.25,0]))
        # Detections at the same location within each image imply exact agreement.
        m=np.array([[1,1,1,4,4,12],[0,0,0,2,2,12.]])
        self.assertAlmostEqual(float(tv(m@w,m@control)),0.)

    def test_map(self):
        from particles import origins,coords,BENCH
        rows=origins()
        self.assertEqual(len(rows),775+len(BENCH))
        self.assertTrue(np.allclose(distance(coords(rows[:5]),coords(rows[2:3])),
                                    [46.3,23.15,0,23.15,46.3],atol=.001))

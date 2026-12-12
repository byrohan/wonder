import unittest
import numpy as np
from scipy import ndimage as nd
from pyproj import Geod
from sonar import Grid,absent_runs,components

class RasterControls(unittest.TestCase):
    def test_random_runs(self):
        rng=np.random.default_rng(370)
        for p in [0,.02,.2,.5,.9,1]:
            for _ in range(8):
                z=np.pad(rng.random((37,55))<p,1)
                a,b=absent_runs(z)
                for diagonal in [False,True]:
                    labels=components(a,b,z.shape[1],diagonal)
                    result=np.zeros(z.size,int)
                    for start,stop,label in zip(a,b,labels):
                        result[start:stop]=label+1
                    truth,n=nd.label(~z,nd.generate_binary_structure(2,1+diagonal))
                    self.assertEqual(labels.max()+1,n)
                    self.assertTrue(np.array_equal(truth.ravel(),result))

    def test_area(self):
        g=Grid()
        geod=Geod(ellps="WGS84")
        for row in (0,10000,g.h-1):
            x,y=g.x(0),g.y(row)
            d=.5/g.rate
            a=abs(geod.polygon_area_perimeter([x-d,x+d,x+d,x-d],[y-d,y-d,y+d,y+d])[0])
            self.assertLess(abs(a/g.areas()[row]-1),1e-7)

    def test_diagonal(self):
        z=np.zeros((9,9),np.uint8)
        z[1:-1,1:-1]=1
        np.fill_diagonal(z,0)
        a,b=absent_runs(z)
        self.assertEqual(components(a,b,9,True).max(),0)
        self.assertEqual(components(a,b,9,False).max(),5)

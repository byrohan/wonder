import unittest
import numpy as np
from shapely.geometry import box
from inventory import count_inside, windows, largest_disk
from sonar import absent_runs, components, Grid

class ClipControls(unittest.TestCase):
    def test_intervals(self):
        g=Grid(rate=1000,span=.11,height=.15)
        z=np.zeros((g.h,g.w),np.uint8)
        z[10:130,20:100]=1
        z[40:70,40:60]=0
        a,b=absent_runs(z)
        label=components(a,b,g.w)
        q=windows(box(g.x(9.5),g.y(79.5),g.x(49.5),g.y(7.5)),g)
        self.assertEqual(int(sum(q[1]-q[0])),40*72)
        self.assertEqual(int(sum(count_inside(a,b,slice(None),[q])[0])),40*2+70*10+30*10)
        self.assertEqual(int(sum(count_inside(a,b,label>0,[q])[0])),30*10)
        x,y,r,eps=largest_disk(a[label>0],b[label>0],g)
        self.assertTrue(930<r<950)
        self.assertLess(abs(x-g.x(49.5)),.001)

    def test_sentinel(self):
        a=np.array([5,20,40])
        b=a+4
        x=np.array([0,5,14,24,47,80])
        y=x+3
        self.assertEqual(count_inside(a,b,slice(None),[(x,y)])[0].tolist(),[0,3,0,0,0,0])

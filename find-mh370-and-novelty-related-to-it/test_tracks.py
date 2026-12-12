
import unittest
import numpy as np
import pandas as pd
from ship_tracks import scheduled,ring,km2
from progress_maps import fit,PIXELS,XY
import shapely as sh

class TestLater(unittest.TestCase):
    def test_dates(self):
        d=pd.Series(pd.to_datetime(['2025-03-24 23:30','2025-03-25 00:30','2025-03-28 23:30',
                                   '2025-03-29 00:30','2025-12-30 16:30','2026-01-23 15:30',
                                   '2026-01-23 23:30','2026-01-24 00:30']))
        self.assertEqual(scheduled(d,0).tolist(),[False,True,True,False,False,True,True,False])
        self.assertEqual(scheduled(d,8).tolist(),[True,True,False,False,True,True,False,False])

    def test_stationary_segments(self):
        lines=sh.linestrings(np.array([[[1.,1.],[1.,1.]],[[1.,1.],[1.,1.]]]))
        self.assertAlmostEqual(km2(ring(lines,1)),np.pi,delta=.002)

    def test_fit(self):
        for n in (10,18):
            t,res=fit(n)
            self.assertLess(np.sqrt(np.mean(res**2)),650)
            for p,x in zip(PIXELS[n],XY):
                self.assertLess(np.linalg.norm(np.asarray(t*tuple(p))-x),1400)

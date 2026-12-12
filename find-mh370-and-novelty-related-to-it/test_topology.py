import unittest

from shapely import box
from shapely.geometry import MultiPolygon

from geo import solid
from topology import intersections

class Connectivity(unittest.TestCase):
    def test_island_and_open_cove(self):
        coast=box(0,0,10000,10000)-box(1000,1000,4000,4000)-box(7000,7000,11000,9000)
        island=box(2000,2000,3000,3000)
        footprint=MultiPolygon([coast,island])
        windows=[box(1000,1000,4000,4000),box(7000,7000,10000,9000)]
        self.assertEqual(list(intersections(windows,footprint)),[1,0])
        self.assertEqual(list(intersections(windows,solid(footprint))),[9,0])
        self.assertEqual(solid(footprint).area-footprint.area,8e6)

    def test_one_metre_outlet(self):
        shape=box(0,0,10000,10000)-box(1000,1000,4000,4000)-box(0,2000,1000,2001)
        self.assertAlmostEqual(solid(shape).area,shape.area)
        self.assertGreater(solid(shape.buffer(1)).area-shape.buffer(1).area,8e6)

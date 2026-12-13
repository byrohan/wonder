from itertools import product
from random import Random
import unittest
from math import inf
from timing import Rule, conflicts, project
from driveway import basic, ferrara, analyze

class Timing(unittest.TestCase):
    def test_small_networks(self):
        rng=Random(123)
        for _ in range(200):
            nodes=['a','b','c']
            rules=[Rule(name,'zero',name,-3,3) for name in nodes]
            for k in range(3):
                x,y=rng.sample(nodes,2)
                lo=rng.randint(-5,5)
                rules.append(Rule(str(k),x,y,lo,lo+rng.randint(0,5)))
            vals=[]
            for times in product(range(-3,4), repeat=3):
                m=dict(zip(nodes,times),zero=0)
                if all(r.lo<=m[r.end]-m[r.start]<=r.hi for r in rules):
                    vals.append(m['b']-m['a'])
            self.assertEqual(project(rules,'a','b'),(min(vals),max(vals)) if vals else None)

    def test_bundles(self):
        self.assertEqual(len(conflicts(basic()+ferrara())),2)
        self.assertEqual(project(basic(link=None),'zero','N'),(-inf,inf))
        self.assertIsNone(project(basic(link=None)+ferrara()[:2],'zero','N'))
        self.assertIsNotNone(project(basic(link=110)+ferrara()[2:],'zero','N'))
        self.assertIsNone(project(basic(link=109)+ferrara()[2:],'zero','N'))
        self.assertIsNotNone(project(basic(park='during')+ferrara()[2:],'zero','N'))

    def test_direct_sum(self):
        n=[3312-x-y-z for x,y,z in product(range(30,43),range(30,41),range(120,181))]
        self.assertEqual(project(basic(),'zero','N'),(min(n),max(n)))
        self.assertEqual(analyze()['first_sighting_cue_discrepancy_s'],12)

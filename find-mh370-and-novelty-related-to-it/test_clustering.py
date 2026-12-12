import unittest
from math import comb
import numpy as np
from scipy.sparse.csgraph import connected_components
from objects import objects
from clustering import distances,shuffle,cluster

class Pleiades(unittest.TestCase):
    def test_scene_counts(self):
        a=objects()
        self.assertEqual(np.bincount(a['kind']).tolist(),[0,2,12,17,27,12])
        shuffled=shuffle(a['kind']==5,a['scene'],np.random.default_rng(99),100)
        for scene,n in enumerate([1,0,2,9],1):
            self.assertTrue((shuffled[:,a['scene']==scene].sum(axis=1)==n).all())

    def test_quartet(self):
        a=objects()
        d=distances(a)
        m=a['kind']==5
        self.assertEqual(int(np.triu(d[m][:,m]<=500,1).sum()),6)
        self.assertLess(d[cluster(a)][:,cluster(a)].max(),252)
        self.assertEqual(int(np.triu(d[m&~cluster(a)][:,m&~cluster(a)]<=500,1).sum()),0)
        g=a["scene"]==4
        adj=d[g][:,g]<=300
        _,labels=connected_components(adj,directed=False)
        self.assertEqual(sorted(np.bincount(labels)[np.bincount(labels)>1].tolist()),[2,2,2,4])
        self.assertEqual(int(np.triu(adj,1).sum()),9)
        # Six edges requires four of the quartet OR any three plus all
        # three other pairs. There are exactly nine labels in this scene.
        exact=(comb(32,5)+4)/comb(36,9)
        self.assertAlmostEqual(exact,.00213908,8)

import unittest
from bag_crosscheck import LAX, ORD, SIMPSON, fits

class ThroughJourney(unittest.TestCase):
    def test_positives(self):
        self.assertEqual(len(list(fits())),81)
        self.assertEqual(list(fits(LAX,ORD)),[SIMPSON])
        self.assertEqual(list(fits(ORD,LAX)),[SIMPSON])
    def test_absence(self):
        for obs in (LAX,ORD):
            self.assertEqual(list(fits(LAX,ORD,exhaustive=[obs])),[])
            self.assertEqual(len(list(fits(obs,exhaustive=[obs]))),1)
            self.assertEqual(len(list(fits(obs))),3)
    def test_labels(self):
        self.assertEqual(list(fits(LAX,ORD,merge_garments=True)),[])
        for k in LAX.keys()|ORD.keys():
            remaining={a:b for a,b in {**LAX,**ORD}.items() if a!=k}
            self.assertEqual(len(list(fits(remaining))),3)
        self.assertEqual(list(fits(LAX,{1064:'checked'})),[])

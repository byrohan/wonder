import unittest
from split_models import split,analyze,supplier

class TestSplit(unittest.TestCase):
    def test_rows(self):
        s=supplier()
        for k,code in [(89008,36587),(89155,36810),(89579,36810),(21821,36526)]:
            self.assertEqual({c for p,c,q in s[k]},{code})
        self.assertEqual([c for p,c,q in s[93305]],[36587,36526,36563])
        self.assertEqual(len(s[86769]),14)
        self.assertEqual(split(s),(188,108))
    def test_gap(self):
        r=analyze()
        self.assertEqual(tuple(map(sum,zip(*r['by_order_year'].values()))),r['supplier'])
        self.assertEqual(r['with_syms_lead']['remaining'],(0,1))
        self.assertTrue(r['matches_total'])
        self.assertFalse(r['matches_both'])

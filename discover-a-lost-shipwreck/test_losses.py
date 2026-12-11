"""Regression checks with synthetic positions and dimensions."""
import unittest
import numpy as np
import pandas as pd

from losses import canonical, history, parse, score, shuffle, pairs


class LossTests(unittest.TestCase):
    def test_formats(self):
        for example, expected in [('5215',52.25),('521530',52.2583333333),
                                  ('0530.00',5.5),('0053000',5.5),('0133045.0',13.5125)]:
            self.assertAlmostEqual(parse(example),expected)
        self.assertTrue(np.isnan(parse('536020')))
        self.assertTrue(np.isnan(parse('525960')))

    def test_extraction(self):
        u=pd.DataFrame(dict(wreck_id=['a'],surveying_details=[
            'ENTRY 5230.00N, 0053000W. 530000N 063000W. 520060N 0512W.']))
        p=history(u)
        np.testing.assert_allclose(p.lat,[52.5,53])
        np.testing.assert_allclose(p.lon,[-5.5,-6.5])
        self.assertEqual(canonical('SS Trial (Possibly)'), 'TRIAL')

    def test_pair_minimum(self):
        b=pd.DataFrame(dict(wreck_id=['x','y'],surveying_details=[
            '5230.00N, 0053000W. 5230.01N, 0053001W.', '5300N, 0630W.']))
        a=history(b).iloc[:1]
        pairs_found=pairs(a,b)
        self.assertEqual(len(pairs_found),1)
        self.assertLess(pairs_found.m.iloc[0],1.e-5)

    def test_null(self):
        a=pd.DataFrame(dict(wrecklen_m=[80.,30.],wreckwid_m=[12.,6.],h2odepth_m=[10.,92.]))
        b=pd.DataFrame(dict(L=[80.],B=[12.]))
        p=pd.DataFrame(dict(i=[0],j=[0],m=[300.]))
        self.assertTrue(.45<shuffle(a,b,p,'all',5000)[0,0]<.55)
        self.assertEqual(shuffle(a,b,p,'depth',5000)[0,0],1)
        self.assertEqual(score(80,12,80,12,0),0)


if __name__=='__main__':
    unittest.main()

import unittest
from itertools import product
from calls import AFTERNOON, NIGHT, solve, first_fit, gap_limit

class Calls(unittest.TestCase):
    def test_night_against_enumeration(self):
        for ref, phase, gap, pad, delta in [('start',0,0,0,0), ('end',0,0,0,0),
                                            ('start',-30,5,2,-1), ('start',1,27,0,0)]:
            a,b=[r.duration+delta for r in NIGHT]
            window=range(phase-pad, 60+phase+pad)
            feasible=[]
            for x,y in product(window, repeat=2):
                if ref=='end':
                    x,y=x-a,y-b
                if x+a+gap<=y:
                    feasible.append((x,y))
            res=solve(NIGHT,ref=ref,phase=phase,min_gap=gap,pad=pad,delta=delta)
            if not feasible:
                self.assertIsNone(res)
            else:
                self.assertEqual(res['assignments'],len(feasible))
                self.assertEqual(res['starts'],[[min(v),max(v)] for v in zip(*feasible)])

    def test_afternoon(self):
        self.assertEqual(gap_limit(AFTERNOON),11)
        self.assertEqual(first_fit(AFTERNOON, ref='end'),6)
        self.assertEqual(first_fit(AFTERNOON[1:], ref='end', phase=-30),6)
        self.assertIsNone(solve(AFTERNOON,charge=True))
        self.assertIsNone(solve(NIGHT,charge=True))
        self.assertEqual(solve(AFTERNOON)['starts'][1:3],[[0,13],[46,59]])

    def test_four_call_control_by_direct_count(self):
        # Independent summation over the middle two *start* seconds. Count
        # the first and last options in closed form, including the 14:18 row.
        n=0
        for second,third in product(range(60), range(60,120)):
            if second+13>third:
                continue
            last=max(0,180-max(120,third+87))
            for first in range(second-46+1):
                earlier=min(60,first+240-189+1)
                n+=last*earlier
        self.assertEqual(n,solve(AFTERNOON)['assignments'])

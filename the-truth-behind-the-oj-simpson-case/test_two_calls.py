import unittest
from two_calls import watch_checks,chain,punch,clock
class TestCalls(unittest.TestCase):
    def test_independent(self):
        self.assertEqual(watch_checks()[0]['pickup_gap_seconds'],1320)
        self.assertEqual(watch_checks()[0]['kaelin_gap_seconds'],121)
        self.assertEqual(punch(120),['21:46:00','21:55:59'])
    def test_anchor(self):
        self.assertEqual(chain('start')['nicole_calls'],['21:42:00','21:42:59'])
        self.assertEqual(chain('end')['nicole_calls'],['21:44:00','21:44:59'])
        self.assertTrue(all(chain('end',0,60)['fits_claimed_minute'].values()))
    def test_enumerate(self):
        for ref in ('start','end'):
            feasible=[]
            for t in range(60):
                for s in range(180,240):
                    callback=t+(120 if ref=='end' else 0)+300
                    if s>=t+120 and callback>=s+120:
                        feasible.append(callback)
            self.assertEqual(chain(ref)['nicole_calls'],[clock(min(feasible)),clock(max(feasible))])

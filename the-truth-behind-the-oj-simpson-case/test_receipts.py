import unittest
from receipts import candidates, analyze

class Receipts(unittest.TestCase):
    def test_minute_residues(self):
        # Reconstruct by minute-of-hour and ordering alone, bypassing offsets.
        reference=[]
        for a in range(4,1440,60):
            for b in range(12,1440,60):
                if 1110<=a<=b<=1260 and b<=a+74 and a+74<1440:
                    reference.append((a,b,a+74))
        self.assertEqual(sorted(candidates()),reference)

    def test_aliases(self):
        self.assertEqual(list(candidates(early_date=True)),[])
        self.assertEqual(list(candidates(max_order=60,max_close=60)),[(1144,1212,1218)])
        self.assertEqual(len(list(candidates(reject_printed_card=True))),2)
        self.assertEqual(len(list(candidates(max_order=60,max_close=60,error=2))),25)
        self.assertIn((1141,1155,1215),list(candidates(max_order=60,max_close=60,error=3)))

    def test_grid(self):
        r=analyze()
        self.assertEqual(len(r['service_assumption_grid_counts']),48)
        self.assertEqual(r['elapsed_if_close_June12_min'],-1366)

import unittest
from repeated_orders import ORDERS, PRINT, expand, detail, units

class Repeated(unittest.TestCase):
    def test_totals(self):
        for k,total in [(83584,49),(83142,101),(89871,102),(89870,52)]:
            self.assertEqual(sum(r[1] for r in ORDERS[k]),total)
        self.assertEqual(sum(r[1] for r in ORDERS[83142] if r[0]!=17023),94)
    def test_rule(self):
        for k,order in ORDERS.items():
            self.assertEqual(expand(order,'last','all_lines'),PRINT[k])
            self.assertNotEqual(expand(order,'all','once'),PRINT[k])
        self.assertNotEqual(expand(ORDERS[83584][::-1],'last','all_lines'),PRINT[83584])
    def test_sizes(self):
        self.assertEqual(units(PRINT[89871],13),{36587:6})
        self.assertEqual(units(expand(ORDERS[89871],'all','once'),13),{36510:1,36520:1,36587:1})
        with self.assertRaises(ValueError):detail((36810,1,1,1))
    def test_distinguish_rules(self):
        fits=[]
        for pick in ('first','last','all'):
            for repeats in ('once','all_lines','target_lines','last_denominator'):
                if all(expand(r,pick,repeats)==PRINT[k] for k,r in ORDERS.items()):
                    fits.append((pick,repeats))
        self.assertEqual(fits,[('last','all_lines')])
    def test_naive_counts(self):
        self.assertEqual(sum(sum(units(r).values()) for r in PRINT.values()),37)
        self.assertEqual(sum(sum(units(set(r)).values()) for r in PRINT.values()),5)
        self.assertEqual(sum(sum(units(expand(r,'all','once')).values()) for r in ORDERS.values()),17)

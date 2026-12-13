import unittest
from retail import compare
class Retail(unittest.TestCase):
    def test_california(self):
        d=compare()
        self.assertEqual((d['ca_pair_units_in_print'],d['ca_pair_units_in_retail']),(18,13))
        self.assertEqual(d['ca_1990_sales'],3)
        self.assertEqual(max(d['california']['SF']['days_from_nominal_receipt']),143)
    def test_presale(self):
        d=compare()
        self.assertEqual([p['sale_to_invoice'] for p in d['denver']],[4,2])
        self.assertEqual(d['nyc_shortest_lag'],17)
        self.assertEqual(d['denver_price_examples_in_NY_cents'][1]['unexplained_pretax'],300)

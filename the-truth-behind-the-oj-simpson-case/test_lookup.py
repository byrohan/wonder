from lookup import search
import unittest
class TestLookup(unittest.TestCase):
    def test_words(self):
        sample=[('x',"Bloomingdale’s\n  November 4,\n1991 $414.60 36820 and 13239"),
                ('y',"11/04/91 1368200 132391 414.601 1,41460 109.87"),
                ('z','')]
        s=search(sample)
        self.assertEqual(s['empty'],1)
        for name in ['retailer','supplier_order','style_brown','shoe_charge']:
            self.assertEqual(s['units_with_matches'][name],['x'])
        self.assertEqual(s['counts']['charge_date'],2)

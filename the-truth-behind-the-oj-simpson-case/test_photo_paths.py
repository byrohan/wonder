import unittest
from photo_paths import cuts, paths, label_test, price_lead, PAIRS

class Photos(unittest.TestCase):
    def test_contiguous(self):
        r=label_test()
        self.assertEqual(r['first_roll_if_contiguous']['7'],list(range(1,8)))
        for s in ('75','78'):self.assertFalse(r['first_roll_if_contiguous'][s])
        self.assertEqual(r['second_roll_if_contiguous'],[2,3,4])
        self.assertEqual(r['assumed_first_label_if_exhibits_in_exposure_order'],2)
        self.assertEqual(len(set(sum(PAIRS,()))),8)
    def test_common(self):
        self.assertEqual(cuts(paths()),cuts(paths(False)))
        self.assertEqual(cuts(paths()),[['classification'],['same_event_and_person'],
                         ['flammer_source','scull_source']])
        self.assertEqual(cuts({'one':{'a','b'},'two':{'c'}}),[['a','c'],['b','c']])
    def test_color(self):
        r=price_lead()
        self.assertEqual((r['nearest_any'],r['nearest_black']),(17,153))
        self.assertEqual(r['black_invoice_ages_days'],{93675:230,96847:153})

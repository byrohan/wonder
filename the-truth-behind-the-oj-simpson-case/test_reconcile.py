import unittest
import reconcile as r

class Audit(unittest.TestCase):
    def test_splits(self):
        v=r.supplier()
        self.assertEqual([p for p,c,q in v[84328]],[462,463])
        self.assertEqual(len(v[86769]),14)
        self.assertEqual(len(v[88983]),7)
        self.assertEqual(sum(q for p,c,q in v[19728]),10)
        self.assertEqual(r.summary(r.supplier(True))['quantity'],294)

    def test_bridge(self):
        d=r.compute()
        self.assertEqual(d['literal_link']['agreed_lines'],69)
        self.assertEqual(d['candidate_link']['agreed_lines'],70)
        self.assertEqual(d['candidate_link']['unmatched_supplier'],[89870])
        self.assertEqual(d['all_sizes_excluded_except_12']['quantity'],d['leads']['units']+6-2)
        self.assertEqual((d['directory_locations'],d['leads_locations']),(40,37))

    def test_year_split(self):
        x,y=r.compute()['retained_by_order_year'].values()
        self.assertEqual(x['orders_repeating_a_code'],x['multiline_orders'])
        self.assertEqual(y['orders_repeating_a_code'],0)
        self.assertEqual(x['quantity']+y['quantity'],296)

    def test_conflicting_keys(self):
        lead=(1,'test','-','010191',(1,),1)
        with self.assertRaises(KeyError):
            r.link([lead,lead],{1:[(1,36810,1)]},{})

from itertools import product,combinations
import unittest
from reversal import RULES,possible,alternatives

class OrderTest(unittest.TestCase):
    def test_all_subsets_by_enumeration(self):
        # Independent of shortest paths. All weak orders on four labeled events
        # can be embedded into the ordinal positions 0 through 3.
        for n in range(5):
            for ids in combinations(range(4),n):
                works=False
                for a,b,c,d in product(range(4),repeat=4):
                    facts=[a<b,b==c,c<d,d==a]
                    if all(facts[k] for k in ids):
                        works=True
                        break
                self.assertEqual(works,possible([RULES[k] for k in ids]))
    def test_conditional(self):
        d=alternatives()
        self.assertEqual(len(d['minimal_conflicts']),1)
        self.assertTrue(d['earlier_onset_later_notice_possible'])
        self.assertTrue(all(d['possible_if_omitted'].values()))

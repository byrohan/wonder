from itertools import combinations, product
import unittest

from verification_bounds import difference_bounds


class PairedBoundsTests(unittest.TestCase):
    def test_bounds_match_every_missing_outcome_assignment(self):
        dates = range(3)
        watches = [set(w) for n in range(1,4) for w in combinations(dates,n)]
        for labels in product(("yes","no","unknown"),repeat=3):
            yes = {d for d in dates if labels[d]=="yes"}
            no = {d for d in dates if labels[d]=="no"}
            unknown = set(dates)-yes-no
            completions = [yes | set(v) for n in range(len(unknown)+1) for v in combinations(unknown,n)]
            for a,b in product(watches,repeat=2):
                scores = [int(bool(v & b))-int(bool(v & a)) for v in completions]
                self.assertEqual(difference_bounds(a,b,yes,yes|no),(min(scores),max(scores)))


if __name__ == "__main__":
    unittest.main()

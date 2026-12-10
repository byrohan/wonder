from datetime import date
import unittest

from calibrated_watches import METHODS, calibration_data, plans_for, radius
from replay import DAY


def record(y, site=1, error=1, idx=0):
    moon = date(y, 4, 12) + idx*DAY
    r = dict(site_id=site, country="", site="reef", subsite="", season=y, freeze_date=date(y-1,12,17),
             moon=moon, target="target", cue="cue", issue=moon, target_first=moon+(1+error)*DAY, status="advance")
    for m in METHODS:
        for s,n in (("lo",1), ("night",1), ("hi",3)):
            r[m+"_"+s] = moon+n*DAY
    return r


class CalibrationTests(unittest.TestCase):
    def test_equal_visit_weight(self):
        past = [record(2000+i, error=0) for i in range(8)] + [record(2010,error=5)]
        self.assertEqual(radius(past, "calendar"), 0)
        self.assertEqual(radius(past+[past[-1]]*100, "calendar"), 0)

    def test_embargo_and_local_priority(self):
        prior = [record(2000+i) for i in range(4)]
        future = record(2020)
        cutoff = future["moon"]+14*DAY
        self.assertEqual(calibration_data(prior+[future],1,cutoff), ("subsite",prior))
        self.assertEqual(calibration_data(prior+[future],9,cutoff), ("pooled",prior))
        self.assertEqual(calibration_data(prior[:3],1,cutoff), ("published_quantiles",[]))

    def test_current_outcome_cannot_change_issued_window(self):
        earlier = [record(2000+i) for i in range(4)]
        def check(test):
            rows = plans_for(earlier+[test])
            return [(p["method"],p["window"],p["lo"],p["hi"]) for p in rows if p["season"] == 2020]
        self.assertEqual(check(record(2020,error=0)),check(record(2020,error=8)))


if __name__ == "__main__":
    unittest.main()

from datetime import date
import unittest

from community_clock import forecast
from replay import Cycle, DAY
from source_data import Site


class CommunityTests(unittest.TestCase):
    def setUp(self):
        site = Site(1, "", "reef", "", 1.)
        self.cycles = []
        for year in (2014,2015,2016):
            m = date(year,5,5)
            self.cycles.append(Cycle(site,m,{"T":(m+7*DAY,), "A":(m+2*DAY,), "B":(m+3*DAY,), "late":(m+10*DAY,)}))
        self.moon = date(2019,5,5)

    def test_unseen_and_late_species_cannot_move_target(self):
        stats,pdf = forecast(self.cycles,"T",{"new":self.moon,"late":self.moon},self.moon,self.moon)
        self.assertEqual(stats["used_species"],0)
        self.assertEqual(pdf["community_shift"],pdf["target_only"])

    def test_shift_uses_shared_differences(self):
        d = self.moon + 4*DAY
        s,p = forecast(self.cycles,"T",{"A":d-DAY,"B":d},self.moon,d)
        self.assertEqual(s["max_shared"],2)
        self.assertEqual(s["full_shift_night"],s["target_only_night"]+DAY)
        self.assertAlmostEqual(sum(p["community_shift"]),1)
        self.assertTrue(all(x==0 for i,x in enumerate(p["community_shift"]) if i-15<=4))

    def test_reject_future_cues(self):
        with self.assertRaises(AssertionError):
            forecast(self.cycles,"T",{"A":self.moon+DAY},self.moon,self.moon)


if __name__ == "__main__":
    unittest.main()

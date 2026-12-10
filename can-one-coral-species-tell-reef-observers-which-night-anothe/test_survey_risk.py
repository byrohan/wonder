from datetime import date
import unittest

from replay import DAY
from source_data import Site
from survey_risk import candidates, predict
from collections import defaultdict


class DailyTests(unittest.TestCase):
    def test_observation_only_affects_subsequent_forecasts(self):
        s = Site(1,"Taiwan","Lyudao","Gonggan",22.6)
        moon = date(2017,4,11)
        cue, target = "Acropora gemmifera", "Favites pentagona"
        obs = dict(site=s,species=cue,night=moon+DAY,moon=moon)
        roster = defaultdict(list,{(s,target):[cue]})
        rows = candidates([obs],{(s,moon,moon+DAY)},[s],roster)
        at = {(r["target"],r["night"]):r for r in rows if r["moon"]==moon}
        self.assertEqual(at[target,moon+DAY]["states"],(0,))
        self.assertEqual(at[target,moon+2*DAY]["states"],(1,))
        self.assertEqual(at[target,moon+3*DAY]["states"],(2,))
        self.assertEqual(at[target,moon+DAY]["previous_visits"],0)
        self.assertEqual(at[target,moon+2*DAY]["previous_visits"],1)
        self.assertNotIn((cue,moon+2*DAY),at)

    def test_no_cue_baseline_and_prediction_blinding(self):
        row = dict(phase=3,month=5,previous_visits=2,states=(0,0),observed=1,surveyed=True)
        sample = [dict(row,observed=i,phase=i+2,states=(i,0)) for i in (0,1)]
        a = predict(row,sample)
        self.assertEqual(a["lunar_effort"],a["lunar_effort_cues"])
        self.assertEqual(a,predict(dict(row,observed=0,surveyed=False),sample))


if __name__ == "__main__":
    unittest.main()

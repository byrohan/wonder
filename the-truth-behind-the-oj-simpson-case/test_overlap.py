import unittest
from overlap import scenario, wall

class OverlapTests(unittest.TestCase):
    def test_union_by_enumeration(self):
        for radius,minimum in [(0,480),(120,420),(120,480)]:
            times = set()
            for t in range(max(-59,-radius),radius+1):
                for length in range(minimum,481):
                    times.update(range(t+(length+1)//2,t+length))
            self.assertEqual(len(times),max(times)-min(times)+1)
            out=scenario(radius,minimum)
            self.assertEqual(out['score_question_inclusive'],[wall(min(times)),wall(max(times))])
            self.assertEqual(out['score_seconds_that_can_precede_kaelin_call'],len({t for t in times if t<239}))
    def test_uncertainty(self):
        self.assertEqual(scenario()['score_seconds_that_can_precede_kaelin_call'],88)
        self.assertEqual(scenario(0,480)['score_seconds_that_can_precede_kaelin_call'],0)
        self.assertEqual(scenario()['earliest_family_call_if_last'],'21:06:01')
        self.assertEqual(scenario(skew=60)['score_seconds_that_can_follow_kaelin_hangup'],59)

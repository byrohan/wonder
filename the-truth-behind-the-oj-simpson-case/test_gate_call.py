import unittest
from gate_call import timing, window, bounds

class CallWindows(unittest.TestCase):
    def test_ride_and_intervals(self):
        result=timing(45)
        self.assertEqual(result['park_implied_drive'],[20,25])
        self.assertEqual(result['kaelin_implied_click'],[25,35])
        self.assertEqual(result['duration_to_match_kaelin'],[20,25])
        self.assertEqual(result['common_clock_shift_for_ferrara_to_match_kaelin'],[])
        self.assertEqual(result['ferrara_change_to_reach_kaelin'],25)
    def test_buffers(self):
        self.assertEqual(bounds(window(38,45,2,3)),[40,42])
        self.assertEqual(bounds(window(39,45,2,3)),[41,42])
        self.assertIsNone(bounds(window(38,45,3,5)))
        with self.assertRaises(ValueError):window(38,45,-1)
    def test_sensitivity(self):
        base=[r for r in timing(45)['scenarios'] if r['walk']==0]
        self.assertEqual([r['distance_minutes']['Ferrara_early'] for r in base],[5,15,20,23,24])
        self.assertEqual([r['distance_minutes']['Ferrara_late_plus_ten'] for r in base],[0,5,10,13,14])
        self.assertTrue(all(r['distance_minutes']['Kaelin']==0 for r in base))
    def test_extreme(self):
        self.assertTrue(all(r['possible'] is None for r in timing(19)['scenarios']))

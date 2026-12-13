import unittest
from fractions import Fraction
from voicemail import span,needed,destinations

class Mail(unittest.TestCase):
    def test_rounding(self):
        for b in [8,5,1]:
            seconds=[s for s in range(601) if (s+59)//60==b]
            self.assertEqual((min(seconds),max(seconds)),span(b))
        with self.assertRaises(ValueError): span(0)

    def test_capacities(self):
        self.assertEqual(needed([5])['min_outside_recording_s'],[121,180])
        self.assertEqual(needed([5,1])['min_outside_recording_s'],[61,120])
        self.assertEqual(needed([5,1],per_session_overhead=10)['min_outside_recording_s'],[81,140])
        self.assertEqual(needed([5,1],Fraction(3,2))['min_outside_recording_s'],[0,0])
        self.assertEqual(needed([5],Fraction(3,2))['min_outside_recording_s'],[0,30])
    def test_called(self):
        self.assertEqual(destinations(),[])
        self.assertEqual(destinations(False,False,True),['mobile/mobile'])
        self.assertEqual(destinations(True,False,True),[])
        self.assertEqual(len(destinations(False,False)),4)

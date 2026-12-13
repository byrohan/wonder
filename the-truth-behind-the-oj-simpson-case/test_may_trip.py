import unittest
from may_trip import calendar,overlap
class TestMay(unittest.TestCase):
    def test_dates(self):
        events=calendar()
        self.assertEqual([r['weekday'] for r in events.values()],[6,7,6,7])
        self.assertEqual([r['delta_from_sunday'] for r in events.values()],[-1,0,6,35])
    def test_arrival(self):
        self.assertIsNone(overlap(44))
        self.assertEqual(overlap(45),[285,285])
        for radius in range(0,80):
            direct=[x for x in range(1440) if abs(x-240)<=radius and 330-radius<=x<=360+radius]
            self.assertEqual(overlap(radius), [min(direct),max(direct)] if direct else None)

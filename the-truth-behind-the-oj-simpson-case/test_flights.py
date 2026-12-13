import unittest
from datetime import datetime, timezone
from flights import wall, mins, analyze, OUT, BACK

class Flights(unittest.TestCase):
    def test_offsets_and_rollover(self):
        self.assertEqual(wall(12,2345,'LAX').astimezone(timezone.utc),
                         datetime(1994,6,13,6,45,tzinfo=timezone.utc))
        self.assertEqual(wall(12,2400,'ORD'),wall(13,0,'ORD'))
        self.assertEqual(mins(wall(13,541,'ORD'),wall(12,2345,'LAX')),236)
        with self.assertRaises(ValueError):
            wall(12,2360,'LAX')

    def test_date_controls(self):
        data = [(OUT,12,(wall(12,2345,'LAX'),wall(13,541,'ORD'),wall(13,534,'ORD'))),
                (OUT,13,(wall(13,2345,'LAX'),wall(14,543,'ORD'),wall(14,534,'ORD'))),
                (BACK,13,(wall(13,1026,'ORD'),wall(13,1215,'LAX'),wall(13,1231,'LAX')))]
        out = analyze(data)
        self.assertEqual(out['june_13_outbound_tag_to_june_12_departure_min'],-1427)
        self.assertEqual(out['gate_arrival_to_LA_call_min'],144)
        self.assertEqual(out['gate_minus_tentative_touchdown_min'],8)
        self.assertEqual(out['gate_minus_pilot_local_min'],60)
        self.assertEqual(out['june_departure_days_matching_both_gate_times_within_min'][2],[12,13])
        with self.assertRaises(ValueError):
            analyze(data + data[:1])

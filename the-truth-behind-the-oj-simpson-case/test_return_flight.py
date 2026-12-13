import unittest
from return_flight import compare,wall,PERSON,BACK,transitions
class TestReturn(unittest.TestCase):
    def test_separate_legs(self):
        def op(a,b,c):return (wall(13,a,'ORD'),wall(13,b,'LAX'),wall(13,c,'LAX'))
        result=compare({PERSON:op(915,1108,1118),BACK:op(1026,1215,1231)})
        self.assertEqual(result['gate_minutes'],233)
        self.assertEqual(result['tag_minus_passenger_departure_min'],6)
        self.assertEqual(result['difference_gate_arrivals'],67)
        self.assertEqual(result['hypothetical_home_time_minus_gate_min'][0],dict(passenger=52,bag_flight=-15))
    def test_two_witnesses(self):
        s=transitions()
        self.assertTrue(all(s.values()))
        self.assertIn('Kilduff',s[0])
        self.assertIn('Partridge_boarding',s[0])
        self.assertEqual(s[3],['Simpson_deposition'])
        self.assertEqual(s[2],['Simpson_deposition','Partridge_exit_uncertain'])

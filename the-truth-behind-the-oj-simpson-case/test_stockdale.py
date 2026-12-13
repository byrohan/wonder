import unittest
from stockdale import possible_lags, required_correction, contact_histories

class Stockdale(unittest.TestCase):
    def test_range(self):
        self.assertEqual(possible_lags(),set(range(121,240)))
        self.assertEqual(possible_lags(35,32),set(range(-239,-120)))
    def test_displays(self):
        self.assertEqual(required_correction(0),121)
        self.assertEqual(required_correction(60),61)
        self.assertEqual(required_correction(121),0)
        self.assertEqual(required_correction(280,240),1)
        with self.assertRaises(ValueError):required_correction(-1)
    def test_contact(self):
        narrow=[s for s in contact_histories() if s['january_no_contact_since']]
        self.assertFalse(any(r['november_returning_newer_message'] for r in narrow))
        self.assertEqual([r['message'] for r in narrow if r['november_returning_message']],['earlier'])

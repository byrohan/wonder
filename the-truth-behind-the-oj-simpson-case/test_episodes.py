import unittest
from episodes import ATTEMPTS, episodes, frontier, possible

class EpisodeTests(unittest.TestCase):
    def test_span_and_line_independence(self):
        self.assertEqual(3,sum((a.dest,b.dest)==('LA','FL') for a,b in episodes()))
        self.assertFalse(any(possible(a,b) for a,b in episodes(1440)))

    def test_drop_single_constraint(self):
        afternoon = ATTEMPTS[4:6]
        house = ATTEMPTS[7:9]
        night = ATTEMPTS[-2:]
        self.assertEqual([('after',)],frontier(*afternoon))
        self.assertEqual([('forwarded','meal')],frontier(*night))
        self.assertEqual([('mobile','forwarded')],frontier(*house))

    def test_synthetic_strict_positive(self):
        a = type(ATTEMPTS[0])('20:05','M','LA')
        b = type(a)('20:06','M','FL')
        self.assertEqual([()],frontier(a,b))

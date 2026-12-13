import unittest
from ride import placements, recipients, notification

class TestRide(unittest.TestCase):
    def test_no_static_solution(self):
        self.assertEqual(sorted(x['changes'] for x in placements()),[1,2])
    def test_recipient(self):
        self.assertFalse(recipients()['both'])
        self.assertEqual(recipients()['either'],[dict(vannatter=False,other=True)])
    def test_order(self):
        rows=notification()
        self.assertEqual(len(rows),4)
        self.assertFalse(any(r['phillips_handoff'] and r['recalled_first']
                             and r['same_as_recalled'] for r in rows))
        self.assertTrue(any(r['phillips_handoff'] and r['recalled_first'] for r in rows))

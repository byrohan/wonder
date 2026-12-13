import unittest
from satchel import BAGS, locations, cases, identify
class TestSatchel(unittest.TestCase):
    def test_single_conflict(self):
        conflicts = [r for r in cases() if not r['compatible_with_sighting']]
        self.assertEqual(len(conflicts),1)
        c=conflicts[0]
        self.assertTrue(c['white_at_entry_before'] and c['blue_at_entry_before'])
        self.assertFalse(c['additional_item'] or c['unreported_return'])
    def test_relax_either(self):
        for b in BAGS:
            self.assertEqual(locations(BAGS,returned=[b]),{b})
            self.assertEqual(len(locations([b])),1)
        self.assertEqual(locations(BAGS,extra=True),{'other'})
    def test_distinct_question(self):
        self.assertEqual(identify()['False'],['Simpson_qualified'])
        self.assertEqual(identify()['True'],['Kaelin','Park'])

from pathlib import Path
import unittest
from ledger import read_index

class Index(unittest.TestCase):
    def test_counts(self):
        data=Path('DISCREPANCIES.md').read_text()
        groups,files=read_index(data)
        self.assertEqual(list(map(len,groups.values())),[6,9,15])
        self.assertEqual(sorted(sum(groups.values(),[])),list(range(1,31)))
        self.assertIn('reversal.py',files)
        with self.assertRaises(ValueError):read_index(data.replace('| 2 |','| 1 |',1))
        with self.assertRaises(ValueError):read_index(data.replace('| 2 |','| 37 |',1))

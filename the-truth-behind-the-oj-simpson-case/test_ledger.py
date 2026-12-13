from pathlib import Path
import unittest
from ledger import read_index

class Index(unittest.TestCase):
    def test_counts(self):
        data=Path('DISCREPANCIES.md').read_text()
        groups,files=read_index(data)
        self.assertEqual(list(map(len,groups.values())),[9,19,26])
        self.assertEqual(sorted(sum(groups.values(),[])),list(range(1,55)))
        self.assertIn('reversal.py',files)
        self.assertTrue({'gate_call.py','bag_crosscheck.py','stockdale.py'}<=files)
        self.assertEqual([[i for i in row if 30<i<=42] for row in groups.values()],
                         [[31,40],[34,35,36,37,38,41],[32,33,39,42]])
        self.assertTrue({'repeated_orders.py','photo_paths.py','wardrobe.py'}<=files)
        self.assertEqual([[i for i in row if i>42] for row in groups.values()],
                         [[51],[47,52,53,54],[43,44,45,46,48,49,50]])
        with self.assertRaises(ValueError):read_index(data.replace('| 2 |','| 1 |',1))
        with self.assertRaises(ValueError):read_index(data.replace('| 2 |','| 99 |',1))

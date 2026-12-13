from wardrobe import histories, money
import unittest

class Wardrobe(unittest.TestCase):
    def test_referents(self):
        rows=list(histories())
        self.assertEqual({r['referent'] for r in rows if r['possible_kept_cashmere']},{'old_top'})
        self.assertFalse(any(r['kept_cashmere_is_film_top'] for r in rows))
    def test_zipper(self):
        rows=[r for r in histories() if r['worn']=='filmed_fleece']
        self.assertEqual({r['zipper'] for r in rows},{True,False})
        self.assertEqual({r['piping'] for r in rows},{False})
        self.assertTrue(all(r['available'] for r in rows))
        self.assertTrue(any(r['available'] and r['worn']=='different' for r in histories()))
    def test_transfers(self):
        for price in range(1,2000):
            result=money(price)
            self.assertEqual(result['tip'],1000)
            self.assertEqual(result['meal_change_to_kaelin']+price,2000)
        for p in (0,2000):
            with self.assertRaises(ValueError):money(p)

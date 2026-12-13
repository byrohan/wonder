import unittest
from store import join, near, ROWS
from purchase import reconcile, RATE, taxed, bases, sale

class StoreTests(unittest.TestCase):
    def test_day_not_order(self):
        matched=join(ROWS)
        self.assertEqual(4,len(matched))
        self.assertEqual([13239],near(matched,17))
        self.assertEqual([],near(matched,16))
        self.assertEqual([13239,95102],near(matched,66))
        self.assertEqual(133,matched[95102]['order_to_invoice'])

    def test_fail_closed(self):
        with self.assertRaises(ValueError):join(ROWS+[ROWS[0]])
        with self.assertRaises(ValueError):join(ROWS[1:])
        self.assertEqual([],near(join(ROWS,day='1990-12-18'),500))

    def test_total(self):
        self.assertEqual([38300],bases(41460))
        self.assertEqual([10150],bases(10987))
        self.assertEqual(10987,taxed(2*sale(5500)+sale(3500)))
        self.assertNotEqual(10987,taxed(3*sale(5500)))
        for method in ('total','lines','units'):
            r,=reconcile(10987,7700,RATE,method)
            self.assertEqual(2449 if method=='units' else 2450,r)

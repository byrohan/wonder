import unittest
from bridge import minimum,slots

class Chicago(unittest.TestCase):
    def test_aligned(self):
        for policy in ('start','end','either'):
            self.assertEqual(slots(policy),[])
        self.assertEqual(slots('end',skip=True),[0])

    def test_required(self):
        self.assertEqual(minimum('start','both')['seconds'],61)
        self.assertEqual(minimum('start','hotel')['seconds'],121)
        self.assertEqual(minimum('start','airline')['seconds'],121)
        self.assertEqual(minimum('end','hotel')['seconds'],61)
        self.assertEqual(minimum('end','airline')['seconds'],16)
        self.assertEqual(minimum('end','airline',durations=(1,30,60))['seconds'],2)

    def test_extremal_examples(self):
        # At an offset of 121, a hotel start can coincide with the last
        # second of the ticket minute. At +16 the activity can follow a
        # 15-second 08:25:00 call if the hotel records the end.
        self.assertEqual(slots('start',h=(-121,-121)),[0])
        self.assertEqual(slots('start',h=(-120,-120)),[])
        self.assertEqual(slots('end',p=(16,16)),[1])
        self.assertEqual(slots('end',p=(15,15)),[])

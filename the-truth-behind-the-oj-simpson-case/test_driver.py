import unittest
import driver as d

class Driver(unittest.TestCase):
    def test_containment(self):
        shifts=[s for s in range(-1000,1001) if
                all(a<=x+s<b for pair,(a,b) in zip(d.PAIRS,(d.MOTHER,d.HOME)) for x in pair)]
        self.assertEqual(shifts,list(range(-20,12)))
        self.assertEqual(list(d.joint_offset()),[min(shifts),max(shifts)])

    def test_offsets(self):
        for off in range(-600,601):
            for delay in (0,1,75,175):
                a=d.PAGE[0]+off-d.t(50)
                b=d.CALL[0]+delay+off-d.WATCH
                self.assertGreaterEqual(max(abs(a),abs(b)),107)
        self.assertEqual(d.analyze()['minimum_elapsed_error_s'],213)

    def test_tag(self):
        self.assertEqual(d.budget(d.t(95),59),42)
        self.assertEqual(d.budget(d.t(90),59),342)
        for off in range(-180,181):
            w=d.WATCH-off
            a=d.t(95)-off
            self.assertEqual((w-d.CALL[0])+(d.TAG+59-a),d.budget(d.t(95),59))

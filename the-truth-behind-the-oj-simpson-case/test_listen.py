import unittest
from listen import mark, counts, WINDOWS

class Listening(unittest.TestCase):
    def test_order(self):
        self.assertIn("late_she_left_me",mark("I checked my messages. She'd left me a message."))
        self.assertNotIn("late_she_left_me",mark('She had left me a message. Then I checked.'))
        self.assertIn('late_no_new',mark('I checked, there were no new messages.'))
        self.assertNotIn('late_no_new',mark('No new messages. I checked.'))
    def test_ambiguity(self):
        self.assertEqual([],mark("I do not know."))
        self.assertEqual(['first_she_left','first_i_left'],mark('I left a message, she left a message.'))
        self.assertEqual(['checked_my'],mark('I checked my messages. I checked my messages.'))
        self.assertEqual(12, len(set(WINDOWS)))
        self.assertEqual(0,counts([])['unaltered']['n'])

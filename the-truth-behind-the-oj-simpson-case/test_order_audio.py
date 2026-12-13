from order_audio import flags,GRID
import unittest
class Flags(unittest.TestCase):
    def test_order(self):
        self.assertEqual(len(GRID),15)
        self.assertIn('order',flags('bleeding at my house, then I went to the Bronco'))
        self.assertNotIn('order',flags('Bronco, then bleeding at my house'))
        x=flags('believing at my house, and then I went to the Broncos')
        self.assertNotIn('order',x)
        self.assertIn('believing_at_my_house',x)
        self.assertIn('house_then_vehicle',x)
    def test_item(self):
        self.assertIn('case_or_supplies',flags('a battery charger in its case'))
        self.assertNotIn('case_or_supplies',flags('the phone in the bag'))

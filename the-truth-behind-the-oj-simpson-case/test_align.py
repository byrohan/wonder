import unittest
from align import tokens,align,combine
from recital import flags,GRID,MASKS
class TestAudioTable(unittest.TestCase):
    def test_omit(self):
        left='one two three four five'.split()
        gap='extra words that have gone missing here'.split()
        right='six seven eight nine'.split()
        text=[(1,w) for w in left+right]
        audio=[(i,i+1,w) for i,w in enumerate(left+gap+right)]
        regions=align(text,audio)
        self.assertEqual(regions[0]['excess'],7)
        self.assertEqual(combine(regions,regions)[0]['start'],5)
        self.assertFalse(align(text,[(i,i+1,w) for i,w in enumerate(left+right)]))
    def test_alignment(self):
        self.assertEqual(tokens("Lange: Say, didn't you?"),['say','didn','t','you'])
        self.assertFalse(combine([],[]))
    def test_flags(self):
        self.assertIn('sequence',flags('The recital? No. A white T-shirt.'))
        self.assertNotIn('sequence',flags('A white T-shirt. The recital? No.'))
        self.assertIn('slacks',flags('some slacks'))
        self.assertEqual(len(GRID)*len(MASKS)*2,48)

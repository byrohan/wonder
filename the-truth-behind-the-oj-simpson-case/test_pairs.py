import json
import unittest
from sworn import pairs,usable
from audit_pairs import report

class TestPairs(unittest.TestCase):
    def test_two_formats(self):
        sample=['','Q: Was this','the same other item?', '','A: No.', 'Q. What about that other bag?','A. Perhaps.']
        output=list(pairs('a',sample))
        self.assertEqual([p.location() for p in output],[['a',2,5],['a',6,7]])
        self.assertTrue(all(map(usable,output)))
    def test_no_join(self):
        self.assertFalse(list(pairs('b',['Q: This one?', 'MR. LAWYER: Objection.','A: Yes.'])))
    def test_long_number(self):
        self.assertFalse(usable(next(pairs('a',['Q: What did you have in mind?', 'A: 0000 0000']))))
    def test_audit(self):
        line=json.dumps([.99,.95,.94,['a',1,2],['b',3,4]])
        self.assertEqual(report([line])['similarity_80_bidirectional_95'],0)
        with self.assertRaises(ValueError): report([line,line])
    def test_source_partition(self):
        from pathlib import Path
        a,b,c=[json.loads(Path(p).read_text()) for p in
               ['witness-sources.json','more-sources.json','corpus.json']]
        self.assertFalse(set(a)&set(b))
        self.assertEqual(a|b,c)
        self.assertEqual(len(c),288)

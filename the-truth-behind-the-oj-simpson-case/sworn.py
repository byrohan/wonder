"""Recover adjacent Q/A spans from the public transcripts. Only a retrieval aid.
No automated assignment of credibility. Read each hit with surrounding testimony.
"""
import json,re
from archive import lines, fetch, sha
from pathlib import Path
from typing import NamedTuple

SECTIONS={**{f'oj_depo{i}':(1,None) for i in range(1,10)},
          'nov22-96':(124,6944),'nov25-96':(52,9612),'nov26-96':(173,1524),
          'jan10-97':(1847,4031),'jan13-97':(28,3824)}
class Pair(NamedTuple):
    doc:str
    start:int
    end:int
    q:str
    a:str
    def location(self):
        return [self.doc,self.start,self.end]
    def text(self):
        return self.q+' '+self.a

def turns(data,lo=1,hi=None):
    role,start,end,buffer=None,None,None,[]
    for i,raw in enumerate(data[lo-1:hi],lo):
        s=raw.strip()
        if not s: continue
        m=re.match(r'^([QA])[.:]\s*(.*)$',s)
        if m or re.match(r'^(?:[("“]|MR\.|MS\.|MRS\.|THE [A-Z]|BY [A-Z]|[A-Z ]{4,}:|[A-Z ]+EXAMINATION)',s):
            if role: yield role,start,end,' '.join(buffer)
            if m:
                role,start,end,buffer=m[1],i,i,[m[2]]
            else:
                yield 'break',i,i,''
                role=None
        elif role:
            end=i
            buffer.append(s)
    if role:yield role,start,end,' '.join(buffer)

def pairs(doc,data,lo=1,hi=None):
    question=None
    for role,i,j,s in turns(data,lo,hi):
        if role=='A' and question and s:
            start,q=question
            yield Pair(doc,start,j,q,s)
        question=(i,s) if role=='Q' and s else None

def usable(p):
    # Suppress short followups, long digressions, likely phone/account numbers,
    # direct quotations and transcript mechanics. Never publish raw batches.
    return (5<=len(p.q.split())<=70 and 1<=len(p.a.split())<=95 and
            not re.search(r'(?:\d[ .()/\-]*){7,}|\b(?i:page|line|objection)\b|["“”]|[QA][.:] ',p.text()))

def inventory():
    keys=json.loads(Path('sources.json').read_text())
    for doc,(a,b) in SECTIONS.items():
        if sha(fetch(doc,12))!=keys[doc]:raise RuntimeError(doc+' changed')
        yield from pairs(doc,lines(doc),a,b)

if __name__=='__main__':
    from collections import Counter
    data=list(inventory())
    print(json.dumps(dict(paired=Counter(p.doc for p in data),
                         retained=Counter(p.doc for p in data if usable(p))),indent=2))

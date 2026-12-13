"""Retrieve related testimony by explicit source location; read every candidate in context.
Takes additional time and data. No automated witness ID or credibility assessment.
"""
import json,re,sys,argparse
from pathlib import Path
from collections import Counter
from sworn import inventory,SECTIONS,Pair,pairs,usable
from archive import lines,sha,fetch
from retrieve import model,np,progress

# Topics before the first cross-witness run. A single term in the request or
# answer of each passage is sufficient. These are broad search filters.
TOPIC=re.compile(r'\b(?:telephone|phone|cellular|machine|voice ?mail|clock|watch|messages?|billing|called|randa|paula|barbieri|phone ?bill|florida|kato|kaelin|limousine|limo|flashlight|watches|glove[s]?|shirt|windbreaker|apparel|clothes|shoes?|magli|cashier|bill|receipts?|counter|kitchen|sink|towel|charger|leather|carry.on|duff[el]+|knapsack|bags?|leaving|shower|buzzed|intercom|driveway|gates?|recital|check.in|merrill|o.hare|hotel|chicago|flight|airline[s]?|pinky|pinkie|blood|finger|band.?aid|bleeding|golf|bronco|driver|rolls|bentley|rockingham)\b',re.I)

def text_pool(index):
    for doc,key in index.items():
        if doc in SECTIONS:continue
        if sha(fetch(doc,15))!=key:raise ValueError(doc)
        for pair in pairs(doc,lines(doc)):
            if usable(pair) and TOPIC.search(pair.text()):yield pair

def vectors(group,fn):
    idx=sorted(range(len(group)),key=lambda k:len(group[k].text()))
    out=np.zeros((len(idx),384),dtype='float32')
    for offset in range(0,len(idx),32):
        subset=idx[offset:offset+32]
        out[subset]=fn([group[j].text() for j in subset])
        if offset%3200==0:progress('embedded',offset+len(subset))
    return out

def compare(own,others,fn,k=6):
    x=vectors(own,fn)
    y=vectors(others,fn)
    candidates=[]
    for start in range(0,len(x),32):
        similarities=x[start:start+32]@y.T
        for i,row in enumerate(similarities):
            for j in np.argpartition(-row,k)[:k]:
                if row[j]>=.54:
                    candidates.append((-round(float(row[j]),6),start+i,int(j)))
    return sorted(candidates)

def inspect(links,own,others,fn):
    for first in range(0,len(links),200):
        group=links[first:first+200]
        group.sort(key=lambda r:len(own[r[1]].text())+len(others[r[2]].text()))
        for x in range(0,len(group),4):
            block=group[x:x+4]
            queries=[(own[i].text(),others[j].text()) for _,i,j in block]
            scores=fn([z for a,b in queries for z in [(a,b),(b,a)]])
            for t,(neg,i,j) in enumerate(block):
                a,b=scores[t*2:t*2+2]
                print(json.dumps([-neg,round(float(a),5),round(float(b),5),
                                  own[i].location(),others[j].location()]),flush=True)
        progress('scored',first+len(group))

def main(args):
    index=json.loads(Path(args.index).read_text())
    own=[p for p in inventory() if usable(p) and TOPIC.search(p.text())]
    others=list(text_pool(index))
    progress('passages',len(own),len(others),'documents',len(set(p.doc for p in others)))
    fn=model('embed',args.download)
    candidates=compare(own,others,fn)
    progress('pairs',len(candidates))
    if args.limit:candidates=candidates[:args.limit]
    inspect(candidates,own,others,model('nli',args.download))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--download',action='store_true')
    ap.add_argument('--limit',type=int,default=0)
    ap.add_argument('--index',default='witness-sources.json')
    main(ap.parse_args())

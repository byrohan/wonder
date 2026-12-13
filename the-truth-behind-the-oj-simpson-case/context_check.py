"""Re-score the high-scoring pairs with surrounding text and mismatched controls.
Input JSONL is from retrieve.py or witness_search.py. Only local references out.
"""
import argparse, json, re
from functools import lru_cache
from pathlib import Path
from archive import lines
from retrieve import model,progress

@lru_cache(maxsize=300)
def source(doc):
    return lines(doc)

def words(parts):
    # Mask long strings of digits in the local snippets.
    return re.sub(r'(?:\d[ .()/\-]*){7,}','[number] ',' '.join(parts)).split()

def read(pos,n):
    doc,i,j=pos
    rows=source(doc)
    a=words(rows[max(i-30,0):i-1])[-n:] if n else []
    b=words(rows[i-1:j])
    c=words(rows[j:j+29])[:n]
    return ' '.join(a+b+c)

def select(path):
    with path.open() as f:
        return [(x,y) for s,a,b,x,y in map(json.loads,f)
                if s>=.80 and min(a,b)>=.95]

def challenge(links,infer,stable=False):
    # Shift the right side by half a list. This intentionally breaks topical
    # matches but preserves the answer and document distributions. It is not
    # a labeled set of negatives, since coincidences can occur.
    pairs=links+[(x,links[(i+len(links)//2)%len(links)][1]) for i,(x,_) in enumerate(links)]
    results=[[] for _ in pairs]
    for n in (0,12,28):
        prompts=[(read(x,n),read(y,n)) for x,y in pairs]
        order=sorted(range(len(pairs)),key=lambda i:len(prompts[i][0])+len(prompts[i][1]))
        for i in range(0,len(order),4):
            ids=order[i:i+4]
            queries=[p for j in ids for p in (prompts[j],prompts[j][::-1])]
            vals=infer(queries)
            for t,j in enumerate(ids):
                results[j].append(round(float(min(vals[2*t:2*t+2])),5))
            if i%240==0:progress('context',n,'scored',i+len(ids))
    def summary(rows):
        return {'both_at_least_95':[sum(x>=.95 for x in col) for col in zip(*rows)],
                'stable_above_95':sum(min(row)>=.95 for row in rows)}
    if stable:
        return [dict(left=x,right=y,bidirectional_min_scores=row)
                for (x,y),row in zip(links,results) if min(row)>=.95]
    return dict(size=len(links),context_words_each_side=[0,12,28],
                matched=summary(results[:len(links)]),rotated=summary(results[len(links):]),
                examples=[[x,y,row] for (x,y),row in zip(links,results)
                    if (x[0],x[1]) in [('oj_depo2',9194),('oj_depo4',1453),('nov25-96',2838)]])
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('queues',type=Path,nargs='+')
    ap.add_argument('--download',action='store_true')
    ap.add_argument('--stable',action='store_true',help='show stable match locations for manual review')
    args=ap.parse_args()
    score=model('nli',args.download)
    print(json.dumps({p.name:challenge(select(p),score,args.stable) for p in args.queues},indent=2))

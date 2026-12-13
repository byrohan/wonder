"""Audit ranking output by reference. Does not emit any text from the local queue."""
import argparse
import json
from pathlib import Path
from evidence import verify

CITES=[
 ('oj_depo2',9194,9196,'Did you lock the door? A: No.'),
 ('oj_depo8',7352,7359,'bedroom','Did you lock the door? A: Yes.'),
 ('oj_depo4',1449,1467,'in your house',"I don't believe so.","They may have."),
 ('nov25-96',3905,3919,'at your house? A. Yes','driveway','Possibly'),
 ('oj-stmnt',714,717,'on and in your car','at your house'),
 ('oj-stmnt',977,981,'driveway','in your house'),
 ('nov25-96',2822,2840,'Exhibit 899','near the Bentley','believe so'),
 ('nov19-96',2912,2930,'Exhibit 899','behind the Bentley? A. No.'),
 ('nov20-96',2140,2156,'Exhibit 899','A. No.')
]
EXAMPLES={
    ('oj_depo2',9194,'oj_depo8',7357):'different events',
    ('oj_depo4',1453,'nov25-96',3913):'scope and hesitation lost',
    ('nov25-96',2838,'nov19-96',2924):'same exhibit, opposing identifications'
}
def report(lines):
    count,top=0,0
    examples={}
    seen=set()
    for line in lines:
        s,a,b,x,y=json.loads(line)
        key=tuple(x[:2]+y[:2])
        if key in seen:raise ValueError('duplicate')
        seen.add(key)
        count+=1
        top+=int(s>=.8 and min(a,b)>=.95)
        if key in EXAMPLES:examples[EXAMPLES[key]]=[x,y,s,a,b]
    return dict(comparisons=count,similarity_80_bidirectional_95=top,examples=examples)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('queues',type=Path,nargs='*')
    args=parser.parse_args()
    out={'markers':verify(CITES)}
    for q in args.queues:
        with q.open() as stream: out[q.name]=report(stream)
    print(json.dumps(out,indent=2,sort_keys=True))

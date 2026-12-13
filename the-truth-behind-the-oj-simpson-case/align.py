"""Look for possible omissions in the short public text without printing ASR.
Input is local complete timed output from landmarks.py. Always listen to the copy.
"""
from difflib import SequenceMatcher
import re,json,sys
from pathlib import Path
from archive import lines
from listen import ROOT
from evidence import verify

CITES=[('oj-stmnt',18,22,'anonymous','STAR'),('oj-stmnt',647,663,'black pants','Bugle Boy','closet')]

def tokens(text):
    s=text.lower().replace('’',"'")
    s=re.sub(r"(?i)\b(?:simpson|vannatter|lange)\s*:",' ',s)
    s=re.sub(r"(?i)\b(?:o\.? ?j\.?|okay|o\.k\.)\b",lambda m:'ok' if 'k' in m[0] else 'oj',s)
    return re.findall('[a-z]+',s)

def printed():
    return [(n,t) for n,s in enumerate(lines('oj-stmnt'),1) if n>=28 for t in tokens(s)]

def decoded(model):
    path=ROOT/(model+'-interview.jsonl')
    return [(a,b,t) for a,b,word in map(json.loads,path.read_text().splitlines()) for t in tokens(word)]

def align(page,words,threshold=4):
    ref=[t for n,t in page]
    heard=[t for a,b,t in words]
    matcher=SequenceMatcher(None,ref,heard,autojunk=False)
    matches=[block for block in matcher.get_matching_blocks() if block.size>=threshold]
    # Unaligned intervals bounded on both sides by exact multiword runs.
    regions=[]
    for x,y in zip(matches,matches[1:]):
        u,v=x.a+x.size,x.b+x.size
        left,right=words[v-1][1],words[y.b][0]
        excess=(y.b-v)-(y.a-u)
        if excess<6 or right-left<2:continue
        regions.append(dict(start=round(left,2),stop=round(right,2),
                        first_line=page[u-1][0],last_line=page[y.a][0],
                        printed_tokens=y.a-u,decoded_tokens=y.b-v,excess=excess))
    return regions

def combine(a,b):
    out=[]
    for x in a:
        for y in b:
            lo=max(x['start'],y['start'])
            hi=min(x['stop'],y['stop'])
            if hi-lo<2:continue
            if max(x['first_line'],y['first_line'])>min(x['last_line'],y['last_line']):continue
            out.append(dict(start=lo,end=hi,lines=[max(x['first_line'],y['first_line']),
                                                    min(x['last_line'],y['last_line'])],
                            flanking_counts=[x['excess'],y['excess']]))
    return out

def report():
    page=printed()
    a,b=[decoded(m) for m in ['medium.en','large-v3']]
    results={}
    for k in [3,4,5]:
        x,y=[align(page,seq,k) for seq in [a,b]]
        results[str(k)]=dict(single=[len(x),len(y)],intersections=combine(x,y))
    return dict(verified=verify(CITES),words=[len(page),len(a),len(b)],results=results)

if __name__=='__main__':
    print(json.dumps(report(),indent=2))

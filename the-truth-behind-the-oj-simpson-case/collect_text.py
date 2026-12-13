"""Assemble a public transcript index without scraping every related page.
The normal rerun reads only the declared manifest. Use the build flag only to
refresh the index and compare against the fixed release.
"""
import json,re,time,argparse
from pathlib import Path
from archive import CACHE,fetch,sha
MONTHS='oj-jan oj-feb oj-mar oj-apr oj-may oj-jun oj-jul oj-aug oj-sep oct96 nov96 dec96 jan97 feb97'.split()
SELECTED='oj-stmnt oj-lange oj_bet alibi-d alibi-p kardash1 911-1993 nbs-ojs nb-to-oj oct02-31'.split()
CATEGORY=re.compile(r'^(?:[a-z]+_depo\d+|gj_pt\d+|ph_\w+\d+|[pd]m_\d+)$')
def linked(slug,delay):
    src=fetch(slug,delay).decode('latin1')
    return re.findall(r"""(?i)href\s*=\s*["']?([a-z0-9_-]+)\.html""",src)

def selection(delay=30):
    toc=set(linked('index',delay))
    if not set(SELECTED)<=toc:raise ValueError('Check index link changes')
    entries=SELECTED+sorted([d for d in toc if CATEGORY.fullmatch(d)],
                            key=lambda s:(not s.startswith('cr_depo'),'_depo' not in s,s))
    for m in MONTHS:
        for d in linked(m,delay):
            if d!='index':entries.append(d)
    return list(dict.fromkeys(entries))

def build(delay=30):
    data={}
    for doc in selection(delay):
        cold=not (CACHE/(doc+'.html')).exists()
        docbytes=fetch(doc,delay)
        data[doc]=sha(docbytes)
        if cold:print(time.strftime('%H:%M:%S'),doc,len(docbytes),flush=True)
    return data

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build',type=Path)
    args=p.parse_args()
    if args.build:
        data=build()
        args.build.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
        print('documents',len(data))
    else:
        print('For a new index use --build with an output file.')

"""Count record-specific terms in a fixed transcript index or optional local OCR.

No excerpts, numbers associated with individuals or non-public data are returned.
Exact digit groups matter. An OCR miss cannot be treated as an exclusion.
"""
import argparse,json,re
from archive import CACHE,fetch,sha,lines
from vault import SOURCES
from pathlib import Path
from collections import defaultdict
PATTERNS={
    'shoe_charge':r'(?<![0-9])414[.,]\s?60(?![0-9])',
    'shoe_charge_words':r'\bfour hundred (?:and )?fourteen (?:dollars )?(?:and )?sixty\b',
    'charge_date':r'\b(?:nov(?:ember)?\.?\s+(?:0?4(?:th)?|fourth),?\s+\x27?(?:19)?91|11[-/ .]0?4[-/ .](?:19)?91)\b',
    'supplier_order':r'\b13239\b','style_brown':r'\b36820\b',
    'style_black':r'\b36810\b','style_olive':r'\b36887\b',
    'glove_charge':r'(?<!\d)109[.,]\s?87(?!\d)',
    'retailer':r'\bbloomingdale[\x27’]?s?\b',
    'lorenzo':r'\blorenzo\b','magli':r'\bmagli\b',
}
COMPILED={k:re.compile(v,re.I) for k,v in PATTERNS.items()}
def search(pages):
    hits={name:[] for name in COMPILED}
    count=blank=0
    for item,s in pages:
        count+=1
        s=' '.join(s.split())
        blank+=not s
        for key,pattern in COMPILED.items():
            if pattern.search(s):hits[key].append(item)
    return dict(units=count,empty=blank,counts={k:len(v) for k,v in hits.items()},
                units_with_matches=hits)

def text_pages(download):
    for doc,key in json.loads(Path('corpus.json').read_text()).items():
        if not download and not (CACHE/(doc+'.html')).is_file():
            raise FileNotFoundError('Missing '+doc+'. Use --download to cache the fixed selection.')
        if sha(fetch(doc,15))!=key:raise ValueError(doc+' changed')
        yield doc,' '.join(lines(doc))

def images(folder):
    for part,meta in SOURCES.items():
        for p in range(1,1+meta['pages']):
            yield f'{part}/{p}',(folder/part/f'{p:04d}.txt').read_text()

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--download',action='store_true',help='first run only, serial, 15 second minimum interval')
    parser.add_argument('--ocr',type=Path,nargs='+')
    args=parser.parse_args()
    if args.ocr:
        output={path.name:search(images(path)) for path in args.ocr}
    else:
        output={'archive':search(text_pages(args.download))}
    print(json.dumps(output,indent=2,sort_keys=True))

"""Recover the model split behind the 296 versus 299 size-12 disagreement."""
from collections import Counter, defaultdict
from itertools import product
import json
from reconcile import supplier, read_leads, ALIAS, EXTRA
from vault import source

# Pages 460 (catalog), 84 (Oct 3, 1994 airtel), 220–223 (Jan 13, 1995).
MODELS={368:'Lorenzo',365:'Lyon'}
LATER=(190,109)
def split(data):
    counts=Counter()
    for entries in data.values():
        for page,code,n in entries:
            counts[MODELS[code//100]]+=n
    return counts['Lorenzo'],counts['Lyon']

def gap(row,target=LATER):
    return tuple(b-a for a,b in zip(row,target))

def variants():
    # Marginal increments only. The first one is a documented conflict.
    # The last tests a noisy glyph on a duplicate fax against clearer copies.
    for syms,drop_orlando,drop_paranzino,sid in product((0,2),(0,1),(0,1),(0,3)):
        l,y=split(supplier())
        trial=l+syms-drop_paranzino+sid,y-drop_orlando
        yield dict(restore_lead_delta=syms,omit_21821=drop_orlando,
                   omit_last_clipped_86769=drop_paranzino,
                   read_sid_fax_as_four=sid,counts=trial,
                   total=sum(trial),remaining=gap(trial))

def analyze():
    data=supplier()
    year={ALIAS.get(k,k):int(day[-2:])+1900 for _,name,_,day,keys,_ in read_leads() for k in keys}
    year.update({k:1900+int(v[1][-2:]) for k,v in EXTRA.items()})
    assert year.keys()==data.keys()
    rows=list(variants())
    return dict(models=list(MODELS.values()),supplier=split(data),later=LATER,
        residual=gap(split(data)),
        by_order_year={y:split({k:v for k,v in data.items() if year[k]==y})
                       for y in sorted(set(year.values()))},
        with_syms_lead=[r for r in rows if r['restore_lead_delta']==2 and
                        not any(r[k] for k in ['omit_21821','omit_last_clipped_86769','read_sid_fax_as_four'])][0],
        combinations=len(rows),matches_total=[r for r in rows if r['total']==299],
        matches_both=[r for r in rows if r['remaining']==(0,0)],
        pages={p:[source(p,x) for x in pages] for p,pages in {
            '01':[46,431,435,436,437],'02':[84,220,223,230,460,*range(461,470)],
            '06':[333,334]}.items()})

if __name__=='__main__': print(json.dumps(analyze(),indent=2))

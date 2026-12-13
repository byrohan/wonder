"""Test a candidate explanation of duplicate size rows, without inferring buyers.

All page numbers are one-based PDF pages. The data below are manual readings.
Run vault.py with --download for original scans, see README for links.
"""
from collections import Counter
from itertools import product
from evidence import verify
from reconcile import supplier, read_leads
from retail import CA
from vault import source
import json

CITES=[
    ('jun19',4321,4337,'299','distributed','returned'),
    ('nov20-96',5673,5679,'Lorenzo and Lyon','299','sold'),
    ('jan16-97',3749,3755,'brand','Lorenzo shoes','black'),
    ('nov21-96',2658,2660,'size 12','No, I cannot')
]
# Each line is (style code, all sizes, size 12, size 13).
# None denotes an unneeded size outside the target styles, not zero.
# A line can occur more than once, e.g. two widths at Burlington.
BURLINGTON = [
    (15110,8,None,None),(15110,4,None,None),(36010,8,None,None),
    (36087,8,None,None),(36020,6,None,None),
    (36810,8,1,0),(36826,7,1,0)] # Part 2 pp.735-736
# Part 3 p.84 GP-137A lists a 7-pair line (17023) absent from invoice
# 33542 on pp.88 and 86. Use p.90 to check the difficult handwritten sizes.
SAN_JUAN = [(code,n,None,None) for code,n in [
    (15210,10),(15270,6),(17010,8),(17023,7),(33310,8),(33319,8),
    (33325,9),(14170,9),(36010,9),(36020,9)]]+[(36810,9,1,0),(36826,9,1,0)]
# Part 2 pp.481-482 and 505-506, ordered size runs on the picking tickets.
LYON=[36510,36520,36526,36540,36563,36587]
SF=list(zip(LYON,[35,18,8,12,12,17],[3,2,1,1,0,2],[1,1,0,0,0,1]))
CM=list(zip(LYON,[18,9,6,6,6,7],[1,1,0,0,1,1],[1,0,0,0,0,0]))
ORDERS={83584:BURLINGTON,83142:SAN_JUAN,89871:SF,89870:CM}
# Separate manual transcription of the blocks on pp.462 and 465, including
# the denominator and size 13, neither of which is encoded in supplier.txt.
# Fields are (style, size, quantity, denominator), in printed order.
PRINT={
    83584:[(36826,12,1,7)]*7,
    83142:[(36826,12,1,9)]*12,
    89871:[(36587,12,2,17),(36587,13,1,17)]*6,
    89870:[(36587,12,1,7)]*6}
PAGES={'01':[430,436,437],'02':[460,462,463,464,465,481,482,505,506,732,733,735,736],
       '03':[41,42,43,84,86,88,89,90,117,147,212,213]}

def detail(row):
    code,n,twelve,thirteen=row
    if code//100 not in (365,368): return []
    if twelve is None or thirteen is None or min(twelve,thirteen)<0 or twelve+thirteen>n:
        raise ValueError('Incomplete size information')
    return [(code,size,q,n) for size,q in [(12,twelve),(13,thirteen)] if q]

def expand(order, selection, repeat):
    selected=[r for r in order if detail(r)]
    if not selected: return []
    which={'first':selected[:1],'last':selected[-1:],'all':selected}[selection]
    times={'once':1,'target_lines':len(selected),'all_lines':len(order),
           'last_denominator':selected[-1][1]}[repeat]
    return [x for r in which for x in detail(r)]*times

def units(rows,size=12):
    result=Counter()
    for code,s,q,n in rows:
        if s==size: result[code]+=q
    return result

def run():
    raw=supplier()
    grid=[]
    for select,rep in product(('first','last','all'),('once','target_lines','all_lines','last_denominator')):
        matches=[k for k,r in ORDERS.items() if expand(r,select,rep)==PRINT[k]]
        grid.append(dict(selection=select,multiplier=rep,matches=matches))
    total_print=Counter()
    total_detail=Counter()
    audit={}
    for k,order in ORDERS.items():
        baseline=expand(order,'all','once')
        listed=units(PRINT[k])
        actual=units(baseline)
        if [(c,q) for c,s,q,n in PRINT[k] if s==12]!=[(c,q) for p,c,q in raw[k]]:
            raise ValueError('Recheck supplier transcription')
        total_print+=listed
        total_detail+=actual
        audit[k]=dict(lines=len(order),all_sizes=sum(r[1] for r in order),printed=listed,
                      sizes=actual,printed_13=units(PRINT[k],13),sizes_13=units(baseline,13),
                      unique_printed_12=sum(units(sorted(set(PRINT[k]))).values()))
    # The independent store summary counts one more black and one fewer
    # olive for San Francisco. Do not silently treat those sources as one.
    colors=['black','brown','brandi','navy','white','olive']
    compare={name:{c:CA[name]['counts'].get(c,0)-row[2] for c,row in zip(colors,order)}
             for name,order in [('SF',SF),('CM',CM)]}
    # A further test uses an interview estimate rather than a size grid.
    wv={str(clip):sum(n for _,_,n in supplier(clip)[86769]) for clip in (False,True)}
    order_year={k:day[-2:] for _,_,_,day,keys,_ in read_leads() for k in keys}
    order_year.update({89870:'90'})
    subset=[k for k,v in raw.items() if order_year.get(k)=='90' and len(v)>1]
    return dict(verified=verify(CITES),orders=audit,printed=total_print,detail=total_detail,
                printed_12=sum(total_print.values()),detail_12=sum(total_detail.values()),
                dedup_only_12=sum(a['unique_printed_12'] for a in audit.values()),
                compared_rows=sum(map(len,PRINT.values())),rules=grid,
                san_juan_invoice_only=expand([r for r in SAN_JUAN if r[0]!=17023],'last','all_lines')==PRINT[83142],
                retail_minus_ticket=compare,other_order_86769=dict(printed_with_drop_clips=wv,
                  recalled_all_sizes=12),multirow_1990=len(subset),
                untested_multirow_1990=sorted(set(subset)-set(ORDERS)),
                sources={k:[source(k,p) for p in v] for k,v in PAGES.items()})
if __name__=='__main__':print(json.dumps(run(),indent=2))

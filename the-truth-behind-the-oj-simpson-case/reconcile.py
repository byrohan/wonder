"""Audit the size 12 totals as *paper entries*. No inference of unique pairs.
See README for scan ambiguities and source details. No customer identifiers.
"""
from collections import Counter, defaultdict
from pathlib import Path
import csv, json
from evidence import verify
from vault import source
import store

CITES=[
    ('jun19',2870,2888,'12 and 13','40 locations','sales records'),
    ('jun19',4321,4337,'299','distributed','returned','reduced prices'),
    ('nov20-96',5673,5679,'Lorenzo and Lyon','299','sold','40 stores')]
# Each list entry is a store on the corresponding page, in directory order.
DIRECTORY={
456:'Marsh-Huntington Magli-NYC Bettina-WestOrange Oxford-Jackson Saks-Chicago Saks-Dearborn Saks-Troy Saks-ChevyChase Saks-Hackensack Saks-Yonkers',
457:'Paranzino-Charleston Sid-Newton TomJames-Jacksonville Woldenberg-Madison Magli-Phoenix Magli-CostaMesa Magli-SanFrancisco ShoeMart-Norwalk Wallace-ElPaso Bachrach-Decatur',
458:'Battaglia-NMiamiBeach Beck-Bellevue Magli-Orlando TomJames-Denver Levine-Secaucus Syms-Secaucus Sterling-FortLauderdale Saks-NYC TomJames-Dallas Street-BatonRouge',
459:'Bloomingdales-NYC Chernin-Chicago Saks-Frontenac AirOpedic-Westfield Century-NYC Marty-Secaucus Stylegate-Pittsburgh Taymor-Burlington Gonzalez-SanJuan Magli-Gurnee'}
# These two pages end partway through a line. Include or drop just that row.
CLIPS={(463,86769),(466,21821)}
# A candidate association only, not a correction to the transcription.
ALIAS={31173:31178}   # Syms, May 19 1993, with 31181
EXTRA={89870:('Magli-CostaMesa','111390')}
HERE=Path(__file__).resolve().parent

def read_leads():
    with (HERE/'leads.tsv').open() as f:
        rd=csv.reader(f,delimiter='\t')
        next(rd)
        for page,name,flag,entries in rd:
            for entry in entries.split():
                day,keys,qty=entry.split(':')
                yield (int(page),name,flag,day,tuple(map(int,keys.split('+'))),int(qty))

def supplier(drop_clips=False):
    data=defaultdict(list)
    for line in (HERE/'supplier.txt').read_text().splitlines():
        p,*entries=line.split()
        for entry in entries:
            k,values=entry.split('=')
            order=int(k)
            for value in values.split('+'):
                code,rhs=value.split(':')
                units,_,rep=rhs.partition('*')
                n=int(rep or 1) - int(drop_clips and (int(p),order) in CLIPS)
                if int(code)//100 not in (365,368) or int(units)<1 or n<0:
                    raise ValueError(entry)
                data[order].extend([(int(p),int(code),int(units))]*n)
    return dict(data)

def link(leads,raw,alias):
    unmatched=set(raw)
    good=0
    issues=[]
    for p,name,flag,date,keys,expected in leads:
        ids=[alias.get(k,k) for k in keys]
        present=[k for k in ids if k in raw]
        for k in present:
            unmatched.remove(k)  # do not silently reuse any order
        actual=sum(q for k in present for page,style,q in raw[k]) if ids==present else None
        if actual==expected: good+=1
        else: issues.append(dict(lead_page=p,orders=keys,listed=expected,
                                 supplier=actual,store=name))
    return dict(agreed_lines=good,disagreements=issues,unmatched_supplier=sorted(unmatched))

def summary(data):
    codes=Counter()
    multi=repeated=lines=0
    for rows in data.values():
        multi+=int(len(rows)>1)
        repeated+=int(len(set(t[1] for t in rows))<len(rows))
        for _,code,units in rows:
            codes[code]+=units
            lines+=1
    return dict(orders=len(data),lines=lines,quantity=sum(codes.values()),by_code=codes,
                multiline_orders=multi,orders_repeating_a_code=repeated)

def compute():
    leads=list(read_leads())
    raw=supplier()
    place={i:(name,day) for _,name,_,day,orders,_ in leads for k in orders
           for i in [ALIAS.get(k,k)]}
    place.update(EXTRA)
    if place.keys()!=raw.keys(): raise ValueError('Unaccounted order')
    directory={name for names in DIRECTORY.values() for name in names.split()}
    listed={r[1] for r in leads}
    locations={name for name,day in place.values()}
    if not locations<=directory: raise ValueError('Unlisted location')
    closeouts={name for _,name,f,*_ in leads if f=='C'}
    def select(fn):
        return {k:v for k,v in raw.items() if fn(*place[k])}
    for k,rec in store.join(store.ROWS).items():
        if raw[k]!=[(rec['page'],rec['style'],rec['qty'])]:
            raise ValueError(f'Check Bloomingdale listing {k}')
    return dict(directory_locations=len(directory),leads_locations=len(listed),
        supplier_locations_after_candidate_link=len(locations),
        directory_only=sorted(directory-locations),
        outside_leads=sorted(directory-listed),
        leads=dict(lines=len(leads),order_ids=sum(len(x[4]) for x in leads),
            units=sum(x[-1] for x in leads),closeout_units=sum(x[-1] for x in leads if x[2]=='C')),
        literal_link=link(leads,raw,{}),candidate_link=link(leads,raw,ALIAS),
        all_sizes_excluded_except_12=summary(raw),
        without_two_clipped_rows=summary(supplier(True)),
        marked_closeout=summary(select(lambda name,d:name in closeouts)),
        retained_by_order_year={year:summary(select(lambda n,d:d[-2:] in years))
            for year,years in [('1990',{'90'}),('1991-93',{'91','92','93'})]},
        bloom=summary(select(lambda name,day:name=='Bloomingdales-NYC')))

if __name__=='__main__':
    print(json.dumps(dict(compute(),text_anchors=verify(CITES),
        pages={part:[source(part,p) for p in pages] for part,pages in {
            '01':range(429,438),'02':range(456,470)}.items()}),indent=2,sort_keys=True))

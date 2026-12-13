"""Screen a documented purchase against the same merchant's four listed orders.
No assumption that an invoiced pair remained in stock, or was sold to Simpson.
"""
from datetime import date
import json
from evidence import verify
from purchase import taxed, bases, TAX_REFERENCE
from vault import source

CITES = [
    ('jun19',2870,2888,'distribution records','sales records','never done'),
    ('jun20',304,323,'Four or five','buffalo','boot'),
    ('jun20',331,346,'Lorenzo','Black, brown and olive','No, I do not'),
    ('jun20',373,384,'early','Size 12'),
    ('jun20',446,456,'purchases of shoes','specifics'),
    ('jun20',498,504,'did not recall','probably would not'),
    ('oj_depo5',405,422,'Bloomingdale','Dress shoes','winter boots'),
    ('oj_depo5',607,610,'back to Los Angeles','Yes'),
    ('nov20-96',4984,4992,'$160','six colors'),
    ('nov20-96',5692,5702,'Buffalo','September 26','Scull'),
    ('nov20-96',5812,5816,'right foot','Lorenzo','Exhibit 395'),
    ('jan13-97',3694,3725,"can't tell",'shoes'),
]

# The FBI's four NYC department store entries in Part 01 p.434.
# These are order dates, not invoice dates. Part 02 has both, plus size,
# style and quantity. A size 13 in the same order is a different pair.
LEADS = {
    93675:('1991-03-18',1), 95102:('1991-04-19',1),
    96847:('1991-06-03',1), 13239:('1991-10-17',1)}
# order, order date, invoice date, style, size, quantity in that size, page
ROWS = [
    (93675,'1991-03-18','1991-03-19',36810,12,1,468),
    (95102,'1991-04-19','1991-08-30',36887,12,1,468),
    (95102,'1991-04-19','1991-08-30',36887,13,1,468),
    (96847,'1991-06-03','1991-06-04',36810,12,1,469),
    (13239,'1991-10-17','1991-10-18',36820,12,1,466),
    (13239,'1991-10-17','1991-10-18',36820,13,1,466)]
# Part 02 p.460, corroborating catalog in Part 01 p.42.
STYLES={36810:'Lorenzo black',36820:'Lorenzo brown',36887:'Lorenzo olive'}
# Part 02 pp.587–591. Avoid card details. Each summary and corresponding
# statement entry form a single observation. The later one names another label.
CHARGE='1991-11-04'
CONTROL='1992-09-07'
GROSS=41460
PRICE=16000

def days(start,stop):
    return (date.fromisoformat(stop)-date.fromisoformat(start)).days

def join(rows,leads=LEADS,day=CHARGE):
    found={}
    for order,ordered,invoiced,style,size,qty,page in rows:
        if size!=12: continue
        if order in found or order not in leads or (ordered,qty)!=leads[order]:
            raise ValueError(f'Audit failed for {order}')
        if days(ordered,invoiced)<0: raise ValueError('Impossible date order')
        found[order]=dict(ordered=ordered,invoiced=invoiced,style=style,
            catalog=STYLES[style],qty=qty,page=page,order_to_invoice=days(ordered,invoiced),
            days_from_invoice=days(invoiced,day),days_from_order=days(ordered,day))
    if found.keys()!=leads.keys():
        raise ValueError('Incomplete crosswalk')
    return found

def near(found,n):
    return sorted(k for k,v in found.items() if 0<=v['days_from_invoice']<=n)

def analyze():
    joined=join(ROWS)
    base,=bases(GROSS)
    return dict(
        text_anchors=verify(CITES),
        sources={k:[source(k,p) for p in pages] for k,pages in {
            '01':[42,429,434], '02':[459,460,466,468,469,587,589,590,591],
            '08':[83,84,85,86]}.items()},
        historical_tax=TAX_REFERENCE,
        charge_day=CHARGE, size_12_orders=joined,
        candidate_orders_if_max_invoice_age_days={str(n):near(joined,n)
            for n in (7,14,16,17,30,60,66,90,180,365)},
        separate_labelled_charge_day=CONTROL,
        later_charge_min_days_from_any_invoice=min(
            t['days_from_invoice'] for t in join(ROWS,day=CONTROL).values()),
        cents=dict(gross=GROSS, implied_pretax=base, reference_price=PRICE,
              remainder_if_one_at_reference=base-PRICE,
              remainder_if_two_at_reference=base-2*PRICE,
              gross_if_only_reference_pairs=[taxed(PRICE*n) for n in [1,2,3]],
              single_item_exact=taxed(PRICE)==GROSS),
        photo_days_later=days(CHARGE,'1993-09-26'))

if __name__=='__main__':
    print(json.dumps(analyze(),indent=2,sort_keys=True))

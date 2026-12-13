"""Store-side checks for timing, price and the validity of adding printed rows."""
from collections import Counter
import json
from evidence import verify
from vault import source
from reconcile import supplier,read_leads
from store import days,CHARGE,ROWS,join,GROSS,bases,taxed

# Part 3, pp.41–43. No buyer IDs included. Use size 12 dispositions.
CA={
    'SF':dict(order=89871,units_all=102,counts=dict(black=4,brown=2,brandi=1,navy=1,olive=1),
              events=[('1990-12-22','black'),('1990-12-30','olive'),('1991-01-02','black'),
                      ('1991-01-12','black'),('1991-01-12','brown'),('1991-02-02','brandi'),
                      ('1991-02-28','brown'),('1991-03-19','black'),('1991-04-08','navy')]),
    'CM':dict(order=89870,units_all=52,counts=dict(black=1,brown=1,white=1,olive=1),
              events=[('1990-12-17','brown'),('1991-02-18','black'),('1991-02-24','olive'),
                      ('1991-03-03','white')])}
# The 3/19 exchange supersedes a 3/14 size 11.5 sale. Count only the 12 here.
# Both supplier invoices dated Nov 16 (p.465), also approximate receipt date.
ARRIVAL='1990-11-16'
# Part 3, pp.47–50, paired by location, size, model/color. No shared order ID.
DENVER=[('1992-07-16',36840,19500),('1992-09-15',36820,18500)]
INVOICES={22481:'1992-07-20',24245:'1992-09-17'} # Part 2 p.467

def ca_summary(raw,store):
    v=CA[store]
    rows=raw[v['order']]
    if {style for p,style,q in rows}!={36587}:raise ValueError('Review supplier styles')
    if Counter(color for day,color in v['events'])!=v['counts']:raise ValueError('Recheck receipts')
    return dict(supplier_12=sum(q for p,s,q in rows),supplier_olive_12=sum(q for p,s,q in rows),
                store_12=sum(v['counts'].values()),store_olive_12=v['counts']['olive'],
                store_all_sizes=v['units_all'],store_sold_1990=sum(1 for d,c in v['events'] if d<'1991'),
                days_from_nominal_receipt=[days(ARRIVAL,day) for day,color in v['events']])

def compare():
    raw=supplier()
    leads=list(read_leads())
    cal={s:ca_summary(raw,s) for s in CA}
    denver=[]
    for dt,code,price in DENVER:
        (stamp,k),=[(date,keys[0]) for p,name,f,date,keys,qty in leads
                   if name=='TomJames-Denver' and raw[keys[0]]==[(467,code,1)]]
        order='19'+stamp[4:]+'-'+stamp[:2]+'-'+stamp[2:4]
        denver.append(dict(order=k,price_cents=price,code=code,
                           sale_to_supplier_order=days(dt,order),
                           sale_to_invoice=days(dt,INVOICES[k])))
    before_tax,=bases(GROSS)
    seventeen=min(v['days_from_invoice'] for v in join(ROWS,day=CHARGE).values())
    return dict(california=cal,
        ca_pair_units_in_print=sum(v['supplier_12'] for v in cal.values()),
        ca_pair_units_in_retail=sum(v['store_12'] for v in cal.values()),
        ca_1990_sales=sum(v['store_sold_1990'] for v in cal.values()),
        denver=denver,nyc_shortest_lag=seventeen,
        denver_price_examples_in_NY_cents=[dict(unit1=p1,unit2=p2,net=p1+p2,
            hypothetical_total=taxed(p1+p2),unexplained_pretax=before_tax-p1-p2)
            for p1 in (18500,19500) for p2 in (18500,19500) if p1<=p2],
        baton_rouge_retailer_invoice_to_supplier_order=days('1991-03-11','1991-03-12'),
        huntington_listed_codes=sorted({c for p,c,q in raw[81752]}),
        huntington_retail_model='Lorenzo')

if __name__=='__main__':
    cites=[('jun20',67,76,'$38.00','slippers'),('jun20',125,130,'unable to tell','slippers'),
           ('nov20-96',5673,5679,'299','sold','40 stores')]
    print(json.dumps(dict(compare(),anchors=verify(cites),
        sources={k:[source(k,p) for p in pages] for k,pages in {
            '01':[431,434,437],'02':[460,461,465,466,467,468,589,591],
            '03':[41,42,43,47,48,50,58,59,99,183]}.items()}),sort_keys=True,indent=2))

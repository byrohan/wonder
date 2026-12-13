"""Check the court's glove line against the card total, in cents."""
from evidence import verify
from vault import source
import json

CITES=[
    ('jun15',2858,2882,'$55.00','cashmere'),
    ('jun15',3081,3114,'953','70268','two','30','$77.00','$55.00'),
    ('jun15',3148,3169,'last digit','size','color','372-A','No.'),
    ('jun15',3193,3203,'color','size','December 18 of 1990'),
    ('nov06-96',2651,2677,'Thirty percent','Thirty-eight fifty','Seventy-seven'),
    ('nov25-96',7708,7726,'December 18, 1990','two pairs','Manhattan'),
    ('sep11',2043,2056,'29th, 1990','Chicago','Kansas City'),
    ('sep11',2116,2145,'December 29th, 1990','gloves')
]
TAX_REFERENCE='https://www.nyc.gov/html/records/pdf/govpub/2397mm5_06.pdf#page=79'
RATE=400+400+25   # basis points, city + state + transit district
GROSS=10987       # FBI Part 02, PDF p.585 item 022, Part 03 p.95 and p.182
LINE=7700         # court reading of 372-A, two together

def rounded(n,d):
    """Half up, positive numbers only."""
    if n<0 or d<=0:
        raise ValueError()
    return (2*n+d)//(2*d)

def taxed(net,rate=RATE):
    return net+rounded(net*rate,10000)

def bases(gross,rate=RATE):
    return [x for x in range(gross+1) if taxed(x,rate)==gross]

def sale(p,percent=30):
    return rounded(p*(100-percent),100)

def reconcile(gross, line, rate, method):
    pair=line//2
    if method=='total':
        return [x-line for x in bases(gross,rate) if x>=line]
    elif method=='lines':
        return bases(gross-taxed(line,rate),rate)
    elif method=='units':
        return bases(gross-2*taxed(pair,rate),rate)
    raise ValueError(method)

def analyze():
    rest=reconcile(GROSS,LINE,RATE,'total')
    return {
        'passages': verify(CITES),
        'page_links':[source(k,i) for k,i in [('02',585),('03',95),('03',182)]],
        'tax_reference':TAX_REFERENCE,
        'in_cents':{
            'observed_total':GROSS,'taxable_bases':bases(GROSS),
            'court_line':2*sale(5500),'court_line_taxed_alone':taxed(LINE),
            'residual_if_three_identical_pairs':GROSS-taxed(3*sale(5500)),
            'residual_net_by_rounding_unit':{
                m:reconcile(GROSS,LINE,RATE,m) for m in ['total','lines','units']},
            'other_item_list_if_same_markdown':[
                p for p in range(1,GROSS+1) if sale(p) in rest],
            'whole_dollar_list_by_markdown':{
                str(y):[p for p in range(100,GROSS+1,100) if sale(p,y) in rest]
                for y in [0,10,15,20,25,30,35,40,50]},
            'residual_net_by_rate_bp':{str(r):reconcile(GROSS,LINE,r,'total')
                                       for r in (0,800,825,850)},
            'witness_example_total':taxed(2*sale(5500)+sale(3500))
        }
    }

if __name__=='__main__':
    print(json.dumps(analyze(),indent=2,sort_keys=True))

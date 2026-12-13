"""Can whole-hour offsets reconcile the Mezzaluna stamps? Units are minutes."""
import json
from itertools import product
from evidence import verify

CITES = [
    ('feb07',446,488,'6:45 or 6:50','8:30 and 9:00'),
    ('feb07',784,825,'NCR machine','separate machine','time clock'),
    ('feb07',2017,2023,'6:30 and 7:00'),
    ('feb07',2169,2193,'June 13 at 7:04','179.95'),
    ('feb07',2221,2251,'8:18 A.M. on June 12','hour and 14 minutes','closed out'),
    ('feb07',2265,2283,'8:30 and 9:00','179.95'),
    ('feb07',2319,2347,'7:12 P.M.','wrong'),
    ('feb07',3340,3360,"people's 33",'order','check'),
    ('feb07',3400,3410,"June 13, '94, 7:04 A.M.",'wrong'),
    ('feb07',3433,3451,'June 13, 8:18 A.M.', 'after it would be paid'),
    ('feb07',3484,3494,'7:12 P.M.',"6:45'ish",'inaccurate'),
]
# Minutes since local midnight on June 12. Day arithmetic matters.
OPEN = 24*60+7*60+4
CLOSE = 24*60+8*60+18
CARD = 19*60+12
ARR = (18*60+30,19*60)
DEP = (20*60+30,21*60)

def label(t):
    return '%02d:%02d'%divmod(t,60)

def candidates(*, max_order=None, min_service=0, max_close=None,
               departure=DEP, close_before_exit=False, arrival=ARR,
               error=0, early_date=False, reject_printed_card=False):
    """One constant offset per device, stamp + correction = June 12 time.

    Times are minute labels, not exact seconds. Feasibility is existential
    over arrival and departure labels. No assumptions about travel speed.
    """
    close = CLOSE - 1440*early_date
    shifts = sorted({60*k+j for k in range(-24,25) for j in range(-error,error+1)})
    for register, card in product(shifts, repeat=2):
        a,b,c=OPEN+register, CARD+card, close+register
        if reject_printed_card and b==CARD:
            continue
        if not (0 <= a <= b <= c < 1440 and c-a==74):
            continue
        if arrival is not None:
            if a<arrival[0] or (max_order is not None and a-arrival[1]>max_order):
                continue
        if departure is not None:
            if b>departure[1] or (close_before_exit and c>departure[1]):
                continue
        if b-a<min_service or (max_close is not None and c-b>max_close):
            continue
        yield a,b,c

def summarize(**kw):
    cand=sorted(candidates(**kw))
    fields=['open','card','close']
    out={'n':len(cand)}
    if not cand:
        return out
    for i,k in enumerate(fields):
        vals=sorted({row[i] for row in cand})
        out[k]=[label(min(vals)),label(max(vals))]
    out['close_minus_card_min']=sorted({c-b for a,b,c in cand})
    if len(cand)<=8:
        out['solutions']=[list(map(label,row)) for row in cand]
    return out

def analyze():
    # Transparent sensitivity grid. These are scenario choices, not
    # empirical distributions or tolerances inferred from the trial.
    grid={}
    for o,s,c in product((30,60,90,None),(0,10,30),(15,60,90,None)):
        grid[f'{o}_{s}_{c}'] = len(list(candidates(max_order=o,min_service=s,max_close=c)))
    return {
        'elapsed_if_close_June12_min':CLOSE-1440-OPEN,
        'elapsed_if_close_June13_min':CLOSE-OPEN,
        'different_date_same_clock':summarize(early_date=True),
        'order_card_and_departure':summarize(),
        'exclude_uncorrected_card_label':summarize(reject_printed_card=True),
        'also_close_before_exit':summarize(close_before_exit=True),
        'order_within_60min_and_close_within_60min_of_card':summarize(max_order=60,max_close=60),
        'alternative_service_constraint':summarize(max_order=60,min_service=10),
        'no_arrival_anchor':summarize(arrival=None,max_close=60),
        'no_departure_anchor':summarize(departure=None,max_order=60,max_close=60),
        'minute_error_each_clock':{e:summarize(max_order=60,max_close=60,error=e) for e in (1,2,3,4,5)},
        'service_assumption_grid_counts':grid,
    }

if __name__=='__main__':
    print(json.dumps(dict(citations_checked=verify(CITES),**analyze()),indent=2))

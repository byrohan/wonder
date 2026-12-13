"""Can the four afternoon calls and the 22:03 pair fit a common timestamp rule?"""
from dataclasses import dataclass
import json
from evidence import verify

CITES = [
    ('jun21', 2315, 2348, 'Some calls', 'timer', 'when the call'),
    ('jun21', 2386, 2404, 'rounds up', 'actual duration', 'backup'),
    ('jun21', 2412, 2431, '2:18', '3 minutes and 9 seconds', '2:22'),
    ('jun21', 2444, 2459, 'two calls', '46 seconds', '13 seconds'),
    ('jun21', 2460, 2472, '2:23', '1 minute and 27 seconds'),
    ('jun21', 2473, 2489, '2:24', '1 minute and 30 seconds'),
    ('jun21', 2490, 2517, '2:24', '1 minute and 30 seconds', 'four calls'),
    ('jun21', 2556, 2580, '10:03', '33 seconds', 'incomplete', '23 seconds'),
    ('jun21', 2677, 2708, 'in succession', 'answering machine', '33 seconds','23 seconds'),
]
# Offsets from 14:22 and 22:03, in seconds. The displayed minute bins apply
# to a reference point in each call. Default is the start, per the custodian.
@dataclass(frozen=True)
class Call:
    minute: int
    duration: int
    billed: int

AFTERNOON = (Call(-4,189,4), Call(0,46,1), Call(0,13,1), Call(1,87,2), Call(2,90,2))
NIGHT = (Call(0,33,1), Call(0,23,1))

def solve(seq, *, ref='start', phase=0, min_gap=0, pad=0, delta=0, charge=False):
    """Exact integer projection via forward reachability and backward completion.

    A state is the start of one call. Future feasibility depends only on that
    state and the duration. Endpoints are allowed to touch. pad is per-row
    tolerance either side of the minute, phase is a common shift, delta adjusts
    all durations. Counts enumerate possible start assignments, not likelihoods.
    """
    if ref not in ('start','end') or pad < 0 or min_gap < 0 or not seq:
        raise ValueError('invalid timing model')
    d = [(r.billed * 60 if charge else r.duration) + delta for r in seq]
    if min(d) <= 0:
        raise ValueError('nonpositive duration')
    bins = []
    for i, row in enumerate(seq):
        lo = row.minute * 60 + phase - (d[i] if ref=='end' else 0)
        bins.append(range(lo-pad, lo+60+pad))
    paths = [{t:1 for t in bins[0]}]
    for i, domain in enumerate(bins[1:]):
        prev = paths[-1]
        reachable = {}
        for t in domain:
            n = sum(v for s,v in prev.items() if s+d[i]+min_gap <= t)
            if n:
                reachable[t] = n
        if not reachable:
            return None
        paths.append(reachable)
    bounds = [None]*len(seq)
    latest = max(paths[-1])
    for i in reversed(range(len(seq))):
        latest = max(t for t in paths[i] if t<=latest)
        bounds[i] = [min(paths[i]), latest]
        latest -= d[i-1]+min_gap if i else 0
    return dict(assignments=sum(paths[-1].values()), starts=bounds,
                ends=[[a+dur,b+dur] for (a,b),dur in zip(bounds,d)])

def first_fit(seq, **kw):
    return next(p for p in range(181) if solve(seq,pad=p,**kw))

def gap_limit(seq):
    return next(g-1 for g in range(61) if solve(seq,min_gap=g) is None)

def analyze():
    return dict(
        afternoon_s_from_1422=solve(AFTERNOON),
        night_s_from_2203=solve(NIGHT),
        alternative_end_stamp_afternoon=solve(AFTERNOON,ref='end'),
        alternative_end_stamp_night=solve(NIGHT,ref='end'),
        afternoon_end_stamp_symmetric_pad_needed_s=first_fit(AFTERNOON,ref='end'),
        end_stamp_pad_by_duration_change_s={t:first_fit(AFTERNOON,ref='end',delta=t)
                                           for t in [-3,-2,-1,0,1,2,3]},
        end_stamp_possible_if_row_removed={i+1:bool(solve(AFTERNOON[:i]+AFTERNOON[i+1:],ref='end'))
                                           for i in range(len(AFTERNOON))},
        largest_feasible_minimum_gap_s=dict(afternoon=gap_limit(AFTERNOON),night=gap_limit(NIGHT)),
        using_charged_minutes_feasible=[bool(solve(s,charge=True)) for s in (AFTERNOON,NIGHT)],
        nearest_minute_night=solve(NIGHT,phase=-30),
        night_if_2s_shorter=solve(NIGHT,delta=-2),
        night_if_2s_longer=solve(NIGHT,delta=2),
        night_if_5s_gap_required=solve(NIGHT,min_gap=5),
    )

if __name__=='__main__':
    print(json.dumps(dict(citations_checked=verify(CITES),**analyze()),indent=2))

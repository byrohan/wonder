"""Trace testimony about the football photographs back to exposures and roles.

This is a provenance sensitivity analysis, not an examination of the film.
"""
from itertools import combinations
from evidence import verify
from store import ROWS,join
import json

CITES=[
    ('oj_depo2',7172,7186,'11-1/2s','most','12','yes'),
    ('oj_depo5',523,526,'buy shoes','never owned'),
    ('oj_depo5',621,629,'bluish green','style','aesthetically'),
    ('nov25-96',8323,8331,'at times','12'),
    ('nov25-96',8484,8508,'2211','look like','wearing','saying'),
    ('nov25-96',8537,8576,'fraud','shoes','no doubt'),
    ('nov25-96',8590,8602,'Only the shoes','gray','big'),
    ('nov25-96',8640,8654,'tie','shirt','shoes','pants'),
    ('nov25-96',8751,8757,'video','fraud','Not at all'),
    ('nov25-96',8785,8802,'waist up','jacket','fraud','say no'),
    ('jan06-97',1130,1138,'2300','Scull','opinion'),
    ('jan06-97',1850,1866,'Groden','legitimate','overall conclusion'),
    ('jan13-97',3537,3545,'2301','contact sheets','looks like me'),
    ('jan13-97',3633,3656,'pants','tie','doctored',"don't know"),
    ('jan13-97',3657,3671,"didn't wear those shoes",'explanation','No.'),
    ('jan13-97',3676,3695,'November','Buffalo Bills Report','genuine',"can't tell"),
    ('jan13-97',3725,3726,'positive','Yes'),
    ('jan13-97',3754,3760,'November','Scull','Correct'),
    ('jan13-97',3792,3795,'newspaper','2317'),
    ('jan14-97',2081,2089,'27 pictures','another roll'),
    ('jan14-97',2103,2115,'other three','warmups','Miami'),
    ('jan14-97',2291,2307,'7- A.','darkroom','editor','Buffalo Bills Report','2317'),
    ('jan14-97',2312,2335,'November of 1993','page 19','7-A'),
    ('jan14-97',2341,2355,'2303','negative 75','negatives 75'),
    ('jan14-97',2358,2378,'30 negatives','sequentially','2324','2353'),
    ('jan14-97',2393,2399,'three-ring binder','December 27, 1996'),
    ('jan14-97',2473,2484,'2329','7A','November of 1993'),
    ('jan14-97',2493,2510,'September 26, 1993','custody','other three'),
    ('jan14-97',2520,2539,'2354','that 75','first picture','not'),
    ('jan14-97',3755,3766,'inserted','no doubt','altered'),
    ('jan16-97',2960,2986,'Gerald B. Richards','original negatives','30 photographs','7A'),
    ('jan16-97',2989,2998,'examine','pants and shoes'),
    ('jan16-97',3018,3042,'no discernible','contact sheets','Scull'),
    ('jan16-97',3153,3168,'scratches','subjective'),
    ('jan16-97',3257,3259,'7-A','No, sir'),
    ('jan16-97',3429,3446,'Bodziak','Scull','Lorenzo'),
    ('jan16-97',3462,3475,'2297, reel 2, number 4','2298','roll 28','crop shot'),
    ('jan16-97',3476,3486,'2299','22 -- 24-','2300','same picture'),
    ('jan16-97',3487,3493,'2301','2302','27-'),
    ('jan16-97',3501,3510,'78-A','2407','78- A.'),
    ('jan16-97',3511,3528,'2408','same frame','7-A','2407','Yes, I did'),
    ('jan16-97',3532,3543,'eight','Lorenzo shoes'),
    ('jan16-97',3564,3572,'Same style','unsafe stipulation'),
    ('jan16-97',3591,3616,'sole','heel','seam'),
    ('jan16-97',3705,3722,'newspaper','black-and-white','not asked specifically'),
    ('jan16-97',3730,3755,'all shoes','brand','Lorenzo shoes','black'),
    ('nov21-96',2658,2660,'size 12','No, I cannot')
]

# Each pair is explicitly one image and its enlargement. Keep even the
# ambiguous labels in CITES so that linkage does not silently repair the text.
PAIRS=((2297,2298),(2299,2300),(2301,2302),(2407,2408))
ISSUE={'date':'1993-11','section':1,'page':19,'exhibit':2317,'later_print':2329}

def starts(n,labels):
    """Possible first integer labels for contiguous frames. No film standard assumed."""
    return [start for start in range(min(labels)+1) if max(labels)<start+n]

def label_test():
    ordinal=ISSUE['later_print']-2324+1
    return dict(first_roll_if_contiguous={str(x):starts(27,[x,24,27]) for x in [7,75,78]},
                second_roll_if_contiguous=starts(3,[4]),print_ordinal=ordinal,
                assumed_first_label_if_exhibits_in_exposure_order=7-(ordinal-1))

def paths(accept_published_frame=True):
    # To test the narrow statement about wearing the pictured style, each
    # path assumes authentic imagery and correct classification. Failure of
    # the shared examiner or event attribution affects both paths.
    common={'same_event_and_person','classification'}
    result={'scull':common|{'scull_source'},'flammer':common|{'flammer_source'}}
    if accept_published_frame:
        result['dated_frame']=result['flammer']|{'issue_date','frame_link'}
    return result

def cuts(graph):
    names=sorted(set().union(*graph.values()))
    out=[]
    for n in range(len(names)+1):
        for seq in combinations(names,n):
            z=set(seq)
            if all(z & path for path in graph.values()) and not any(c<=z for c in out):
                out.append(z)
    return [sorted(s) for s in out]

def price_lead():
    orders=join(ROWS)
    black={k:v['days_from_invoice'] for k,v in orders.items() if v['style']==36810}
    return dict(black_invoice_ages_days=black,nearest_any=min(v['days_from_invoice'] for v in orders.values()),
                nearest_black=min(black.values()))

def run():
    return dict(verified=verify(CITES),pairs=PAIRS,flammer_exhibits=2*len(PAIRS),
                flammer_exposures_in_comparison=len(PAIRS),dated_issue=ISSUE,
                labels=label_test(),surviving_exposures_without_scull_or_group=len(PAIRS)-1,
                all_paths={k:sorted(v) for k,v in paths().items()},
                minimal_shared_or_joint_exceptions=cuts(paths()),
                without_dated_frame=cuts(paths(False)),nyc=price_lead())
if __name__=='__main__':print(json.dumps(run(),indent=2))

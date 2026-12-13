"""Upper limits for a full normal-speed replay and a test of two dialed-number labels.
This does not infer caller, access, playback, authorship or recorded speech length.
"""
from fractions import Fraction
from itertools import product
import json
from evidence import verify

CITES=[
    ('oj_depo3',4719,4731,'7:06','Message Manager','eight minutes'),
    ('oj_depo3',4740,4755,'assuming',"message from Paula"),
    ('oj_depo3',4834,4854,'eight-minute message','home phone','Possibly'),
    ('oj_depo3',4856,4869,'normal answering machine','two ways'),
    ('nov22-96',5009,5019,'eight-minute message','never heard'),
    ('jun21',2386,2402,'rounds up','actual duration'),
    ('jun21',2529,2545,'6:56','forwarded','5 minutes','not here'),
    ('jun21',2546,2555,'8:55','incoming','voice mail'),
    ('nov22-96',5651,5669,'6:56','five minutes','kitchen'),
    ('nov22-96',5683,5696,'2217','I see numbers'),
    ('nov22-96',5705,5729,'18:56','message manager',"didn't pick up"),
    ('nov25-96',121,134,'434','2216','phone bills'),
    ('nov25-96',144,166,'five minutes','CF',"That's untrue"),
    ('nov25-96',170,195,'2217','2055','another minute'),
    ('jan22-97',295,316,'listened','6:56','computer record'),
    ('jan22-97',410,415,'8:55','retrieved','two times'),
    ('nov25-96',215,230,'Dr. Lenore Walker','Incorrect'),
    ('nov25-96',240,258,'message about golf','all of that',"That's correct","That's untrue"),
    ('nov25-96',326,370,'anybody','out of town','false'),
    ('nov22-96',5239,5247,'home number','local number','cell phone','Florida'),
    ('oj_depo3',4926,4934,'local number','cell phone','Miami'),
    ('nov22-96',6007,6021,'home number','8:58 and 8:59','Possibly','not sure'),
    ('nov25-96',74,91,'home phone','8:58','8:59','may have'),
    ('nov25-96',201,213,'8:58 and 8:59','cell phone number',"That's correct"),
    ('nov25-96',414,418,'local calls not reflected','house'),
    ('jan21-97',2416,2428,'2216','local calls','long-distance')
]
def span(billed):
    """Whole seconds when billing rounds any fractional minute upward."""
    if not isinstance(billed,int) or billed<=0:
        raise ValueError('expected positive integer minutes')
    return 60*(billed-1)+1,60*billed

def needed(read_bills, rate=Fraction(1), per_session_overhead=0):
    """Smallest part of the original billed session outside one full recording.
    Give every advantage to replay. Assume all available seconds are usable
    and even allow resuming on a later call at exactly the right point.
    """
    if per_session_overhead<0 or rate<=0:
        raise ValueError('invalid assumption')
    capacity=sum(max(0,span(b)[1]-per_session_overhead) for b in read_bills)
    content=int(rate*capacity)
    return dict(bills_min=read_bills,rate=str(rate),reserved_s_per_call=per_session_overhead,
                max_content_s=content,
                min_outside_recording_s=[max(0,deposited-content) for deposited in span(8)])

def destinations(use_friday=True,use_monday=True,local_unlisted=False):
    """One called line per entry. Never fill in missing parts of a bill."""
    return ['/'.join(pair) for pair in product(('local','mobile'),repeat=2)
            if (not use_friday or pair==('local','local'))
            and (not use_monday or pair==('mobile','mobile'))
            and (not local_unlisted or 'local' not in pair)]

def run():
    return dict(verified=verify(CITES),bill_bins_s={b:span(b) for b in [8,5,1]},
        scenarios=[needed(b,f,r) for b,f,r in product(((5,),(1,),(5,1)),
                    [Fraction(1),Fraction(5,4),Fraction(3,2)],[0,10,30])],
        labels=[dict(friday=f,monday=m,no_listed_local=h,possible=destinations(f,m,h))
                for f,m,h in product([False,True],repeat=3)])
if __name__=='__main__': print(json.dumps(run(),indent=2))

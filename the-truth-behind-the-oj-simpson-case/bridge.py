"""Could an airline event and a hotel charge be the same uninterrupted call?
A time feasibility screen only. Times are Chicago local seconds relative to 08:00.
"""
import json
from timing import Rule,project
from evidence import verify

CITES=[
 ('feb16',517,528,'6:05','five minutes','so stipulated'),
 ('jul13',162,184,'Thomas Cook','conference call','water running','cut myself'),
 ('jul13',374,390,'three-way','Randa','Hertz'),
 ('jul13',3632,3653,'8:25','15 seconds'),
 ('jul13',3676,3685,'less than 30 seconds','Two minutes'),
 ('jul13',3697,3706,'minute','exhibit 490','Three times'),
 ('aug23',3793,3800,'if she were to testify','June 13, 1994'),
 ('aug23',3824,3838,'8:27','8:24','unable to reach'),
 ('aug23',3839,3856,'no employee','American Airlines','Thomas Cook','8:24'),
 ('aug23',3932,3944,'three-minute','in sync','same call','foundation'),
 ('dec05-96',1360,1392,'8:25','8:32','8:34'),
 ('dec05-96',1430,1456,'8:47','8:48','checked out'),
 ('dec05-96',1486,1492,'8:48','two minutes','8:50'),
 ('oj_depo5',2225,2236,'Exhibit 72','first person','After'),
 ('oj_depo5',2503,2514,'operator','on hold','may have'),
 ('nov25-96',4604,4628,'three-way',"don't recall",'hold','bathroom'),
 ('jan13-97',778,790,'phone call','8:30','Chicago time')]
MINS=[25,32,34]

def rows(policy,h,p,durations=(15,30,60),skip=False):
    # A positive adjustment places actual time later than displayed. One
    # displacement per recording system, using Merrill as time reference.
    rs=[Rule('hotel_error','zero','h_shift',*h),
        Rule('airline_error','zero','p_shift',*p),
        Rule('hotel','h_shift','hotel',27*60,27*60+59),
        Rule('airline','p_shift','airline',24*60,24*60+59)]
    if policy=='start':
        rs.append(Rule('start_before_activity','hotel','airline',0))
    elif policy=='end':
        rs.append(Rule('activity_before_end','airline','hotel',0))
    elif policy!='either':raise ValueError(policy)
    intervals=[]
    for i,(minute,duration) in enumerate(zip(MINS,durations)):
        if i==0 and skip:continue
        t='m'+str(i+1)
        rs.append(Rule('reported_'+t,'zero',t,minute*60,minute*60+59))
        intervals.append((t,duration))
    return rs,intervals

def slots(policy,h=(0,0),p=(0,0),skip=False,durations=(15,30,60),lead=0):
    # The two markers need only be INSIDE the call. Allow a zero-length
    # extra tail and no minimum setup time. This favors compatibility.
    rs,calls=rows(policy,h,p,durations,skip)
    ok=[]
    for split in range(len(calls)+1):
        extra=[]
        for j,(t,d) in enumerate(calls):
            for marker in ('hotel','airline'):
                if j<split: extra.append(Rule('before',t,marker,d))
                else: extra.append(Rule('after',marker,t,0))
        if policy=='start':extra.append(Rule('setup','hotel','airline',lead))
        if project(rs+extra,'zero','hotel') is not None:ok.append(split)
    return ok

def minimum(policy,mode,**kw):
    def success(s):
        h=(-s,s) if mode in ('hotel','both') else (0,0)
        p=(-s,s) if mode in ('airline','both') else (0,0)
        return slots(policy,h,p,**kw)
    lo,hi=-1,600
    if not success(hi):return None
    while hi-lo>1:
        m=(hi+lo)//2
        if success(m):hi=m
        else:lo=m
    return dict(seconds=hi,possible_after_n_merrill_calls=success(hi))

def analyze():
    return dict(anchors=verify(CITES),
        required_adjustment={policy:{scenario:minimum(policy,scenario)
            for scenario in ('hotel','airline','both')} for policy in ['start','end','either']},
        without_first_merrill_call={policy:minimum(policy,'both',skip=True)
                                    for policy in ['start','end','either']},
        start_with_minimum_seconds_before_ticket_activity={
            str(s):minimum('start','both',lead=s) for s in [0,15,30,60,120]},
        varying_first_merrill_duration={str(d):minimum('start','both',durations=(d,30,60))
                                        for d in (1,15,30,60,90)},
        split_calls_allowed_if_separate_activity=True,
        notification_local='08:05',stipulated_minutes=5,
        chicago_time_suggested_in_later_question='08:30',
        question_later_than_first_merrill_at_least_seconds=(30-25)*60-59)

if __name__=='__main__':
    print(json.dumps(analyze(),indent=2,sort_keys=True))

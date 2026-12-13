"""Two conversations in parallel. Times are integer seconds from 21:00 PDT."""
from evidence import verify
import json

CITES = [
    ('cr_depo1',2726,2764,'a minute or two minutes around 9:00','analog clock'),
    ('cr_depo1',5498,5503,'believe now must be Kato'),
    ('cr_depo1',5554,5587,'level of his voice diminish','what were the scores'),
    ('cr_depo1',5653,5665,'seven to eight'),
    ('cr_depo2',3740,3758,'could you tell what room','A: No.'),
    ('cr_depo2',3831,3857,'did you hear anyone say anything? A: No','game on? A: No'),
    ('cr_depo2',3875,3889,'Yes, eight','halfway or later'),
    ('nov22-96',6007,6025,'8:58 and 8:59','home alone'),
    ('nov22-96',6131,6133,"Kato's in his room",'Christian Reichardt, right? A. Yes'),
    ('nov22-96',6177,6187,'last call','about 9','Nicole answered'),
    ('nov22-96',6233,6243,'within ten minutes','outside of his room'),
    ('oj_depo3',7094,7095,"remember the order","I don't"),
    ('oj_depo3',7300,7304,'last phone call','believe so'),
    ('oj_depo3',7335,7337,'Christian may have been the next thing'),
    ('nov19-96',1692,1728,'2103','to San Diego for 8 minutes','9:11 p.m.'),
    ('mar22',1137,1140,'eight minutes','9:03'),
    ('mar22',1168,1188,'seven-minute','still on the phone','five for the skycap'),
    ('kk_depo1',2296,2302,'during the Tom call','jets off'),
    ('kk_depo3',4058,4063,'during a phone call',"don't know which"),
    ('oj_depo3',7536,7557,'because I could see him through the door','grabbed some money'),
]

def wall(t):
    h,m = divmod(t+21*3600,3600)
    m,s=divmod(m,60)
    return f'{h:02d}:{m:02d}:{s:02d}'

def scenario(radius=120, shortest=420, last_paula=-60, min_tom=421, skew=0):
    # Intervals are half-open. Earliest handset reuse is one second after
    # the start of the last prior call. The family call follows immediately.
    # No invented minimum talk time or switching delay beyond this bound.
    a = max(-radius,last_paula+1) if last_paula is not None else -radius
    starts=range(a,radius+1)
    question=range(a+(shortest+1)//2,radius+480)  # every second in union
    assured=range(239+skew,180-skew+min_tom)
    possible=range(180-skew,239+skew+480)
    return {
        'parameters':[radius,shortest,last_paula,min_tom,skew],
        'score_question_inclusive':[wall(question.start),wall(question.stop-1)],
        'kaelin_definitely_on_call_if_assumptions_hold_inclusive':
            [wall(assured.start),wall(assured.stop-1)] if assured else None,
        'score_seconds_that_can_precede_kaelin_call':sum(t<assured.start for t in question),
        'score_seconds_that_can_follow_kaelin_hangup':sum(t>=assured.stop for t in question),
        'score_seconds_forced_outside':sum(t not in possible for t in question),
        'earliest_family_call_if_last':wall(starts.start+shortest),
        'latest_family_call_if_no_gaps':wall(radius+480),
        'slack_to_2111_after_latest_no_gap_start_s':11*60-(radius+480)
    }

if __name__=='__main__':
    print(json.dumps({
        'verified':verify(CITES),
        'parameters':['clock_radius','min_reichardt_length','earliest_prior_call',
                      'min_kaelin_length','additional_kaelin_clock_uncertainty'],
        'exact_eight_at_nine':scenario(0,480),
        'approximate':scenario(),
        'approximate_with_eight':scenario(shortest=480),
        'seven_minute_tom':scenario(min_tom=420),
        'one_minute_skew':scenario(skew=60),
        'without_prior_call_constraint':scenario(last_paula=None),
        'all_family_call_times_conditional':'Depends on accepting the trial order of calls. Earlier he expressed uncertainty.'
    },indent=2))

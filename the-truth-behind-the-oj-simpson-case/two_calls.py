"""Two separate events at 9:37 and the order of the three glasses calls.
All parameters in seconds relative to 21:37 on June 12, 1994.
"""
from timing import Rule,project
from evidence import verify
from itertools import product
import json
CITES=[
 ('gj_pt1',844,860,'9:40, 9:45','immediately','pretty sure'),
 ('nov19-96',6669,6697,'9:40, 9:45','June','regular phone record','9:37'),
 ('nov19-96',1932,1946,'9:37 to San Diego','7 minute','immediately'),
 ('kk_depo1',3592,3611,'9:37','9:33'),
 ('jul06',1809,1825,'9:37 P.M.','two minutes','940 P.M.','2 minutes'),
 ('jul06',1830,1836,'stipulated','receive and accept'),
 ('feb07',2414,2441,'stipulate','accurate','9:37'),
 ('feb07',2461,2481,'hold','gutter'),
 ('oct25-96',298,331,'9:37','about two minutes','end of the call'),
 ('oct25-96',344,359,'curb','the envelope','handwriting'),
 ('ph_jun30',5685,5708,'Karen Crawford','sidewalk','9:15','9:00'),
 ('ph_jun30',5718,5736,'envelope',"No, I didn't"),
 ('ph_jun30',5745,5760,'Yes, it was','told to'),
 ('feb07',2617,2637,'five minutes','9:45','Nicole'),
 ('sep26',981,985,'five minutes','9:43'),
 ('oct25-96',371,412,'another phone call','on hold','hung around for a couple'),
 ('oct25-96',434,462,'ten minutes to','watch','video','out the door'),
 ('feb07',2742,2764,'TEN MINUTES','walk out the door'),
 ('feb07',2789,2811,'9:33','9:50'),
 ('ph_jun30',5541,5551,'9:33','initialed his time card'),
 ('ph_jun30',5666,5684,'a minute or two','My watch'),
 ('ph_jun30',5823,5837,'Not physically','15 to 20 minutes','last saw'),
 ('gj_pt2',1265,1276,'9:33','15 to 20 minutes'),
 ('feb07',663,676,'did not see him leave'),
 ('feb07',784,799,'NCR machine','not off')]
def clock(s):
    minutes,sec=divmod(37*60+s,60)
    hr,minute=divmod(minutes,60)
    return f'{21+hr}:{minute:02}:{sec:02}'

def bounds(rules,event):
    b=project(rules,'zero',event)
    return [clock(x) for x in b] if b else None

def chain(origin='end',duration_slack=0,gap_slack=0,clock_slack=0):
    # 21:37 and 21:40 are treated as reported minute bins. The parties used
    # approximate language. No claim that the network has second-level precision.
    prefix=[
        Rule('restaurant','zero','start',-clock_slack,59+clock_slack),
        Rule('first_duration','start','end',120-duration_slack,120+duration_slack),
        Rule('on_hold','start','pickup',0),Rule('found','pickup','end',0),
        Rule('calls_in_order','end','family',0),
        Rule('family','zero','family',180-clock_slack,239+clock_slack),
        Rule('family_duration','family','done',120-duration_slack,120+duration_slack)]
    rules=prefix+[Rule('sequential','done','callback',0),
                  Rule('about_five',origin,'callback',300-gap_slack,300+gap_slack)]
    return dict(five_minutes_after=origin,slack=[duration_slack,gap_slack,clock_slack],
                pickup=bounds(prefix,'pickup'),nicole_calls=bounds(rules,'callback'),
                fits_claimed_minute={clock(t):bool(project(rules+[Rule('check','zero','callback',t,t+59)],'zero','callback'))
                                     for t in [360,480]})

def watch_checks():
    # No bound is claimed on the actual time. Ask how far the estimates must
    # move if one treats the two independent 9:37 entries as start minutes.
    return [dict(earliest_or_latest_event_slack_s=e,
                 pickup_gap_seconds=max(0,22*60-e),
                 kaelin_gap_seconds=max(0,3*60-59-e))
            for e in (0,60,120,180,300,600,1200,1320)]

def punch(offset=120):
    # The manager last saw him 15 to 20 minutes later. No assertion he saw the exit.
    return bounds([Rule('card','zero','out',-240-offset,-181+offset),
                   Rule('last_seen','out','last',900,1200)],'last')
def run():
    return dict(verified=verify(CITES),differences=watch_checks(),
        variations=[chain(o,d,g,c) for o,d,g,c in product(('start','end'),(0,30),(0,60),(0,60))],
        last_sighting_at_clock_uncertainty_s={s:punch(s) for s in [0,60,120,300]})
if __name__=='__main__':print(json.dumps(run(),indent=2))

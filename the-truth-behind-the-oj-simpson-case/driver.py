"""Clock-offset cancellation and the driver's call sequence, 12 June 1994."""
from evidence import verify
import json

CITES = [
    ('gj_pt2', 4002,4012, "I DIDN'T LOOK AT MY WATCH", '11:35'),
    ('ph_jul05', 580,592, 'paging', '10:50'),
    ('ph_jul05', 637,655, '11:15', '10:55'),
    ('ph_jul05', 753,782, '10:56, 10:57','almost simultaneously'),
    ('ph_jul05', 1316,1322, '11:35', 'trunk'),
    ('ph_jul05', 1740,1776,'my watch','hands on it','just set it on the 1st'),
    ('ph_jul05', 2090,2108, 'couple minutes off', 'vague', 'boss'),
    ('ph_jul05', 2126,2145, 'watch','11:15','10:55','couple minutes'),
    ('mar28', 2854,2868,'give or take a minute'),
    ('mar28', 3851,3891,'10:46','thirty seconds','two minutes 20 seconds'),
    ('mar28', 3919,3939,'10:49:07','no answer'),
    ('mar28', 3959,3974,'10:52:17', 'yes'),
    ('mar28', 4136,4138,'first he told me','11:15'),
    ('mar28', 4314,4331,'two minutes and 55 seconds','10:55 and 12 seconds'),
    ('mar28', 5668,5683, '11:35','skycap'),
    ('mar28', 7826,7841, 'by 11:35','10 minutes'),
    ('mar29', 4834,4854, '11:32 on June 13th','LAX'),
    ('mar29', 4881,4917,'minutes off','no idea'),
    ('mar30', 627,629,'stipulated','limousine'),
    ('nov20-96', 1114,1150, '198','10:43, and 44 seconds'),
    ('nov20-96', 1172,1182, '10:44 and 24','10:46 and 30'),
    ('nov20-96', 1214,1222, '10:49:07','10:48:13','10:48:38','figured'),
    ('nov20-96', 1236,1256, '59 seconds','10:50:06','10:49:27','10:49:48'),
    ('nov20-96', 1262,1282, '10:50:39','10:51:49','not answered'),
    ('nov20-96', 1294,1322,'10:52:17','10:55:12'),
    ('nov20-96', 2270,2276,'11:15','11:30'),
]

def t(m,s=0):
    """Seconds after 22:00, minutes continue after the hour."""
    return m*60+s

PAGE = (t(43,44), t(44,24))
MOTHER = (t(46,30), t(46,30)+140)
HOME = (t(49,7), t(50,6))
MISSED = (t(50,39), t(51,49))
CALL = (t(52,17), t(55,12))
PAIRS = ((t(48,13),t(48,38)),(t(49,27),t(49,48)))
TAG = t(92)
WATCH = t(55)

def relative_offset(pair, interval, pad=0):
    """Range of common shifts keeping both attempted calls inside [start,end)."""
    start, end = interval
    return start-min(pair)-pad, end-1-max(pair)+pad

def joint_offset(pad=0):
    spans = [relative_offset(p,i,pad) for p,i in zip(PAIRS,(MOTHER,HOME))]
    return max(a for a,_ in spans),min(b for _,b in spans)

def budget(arrival, tag_latest=0, relative_clock=0, report_change=0):
    """Seconds for watch-reading delay PLUS curb-to-print delay.

    In real time let C be recorded callback start, W the moment of a watch
    reading, A airport arrival, T tag issue. The exact identity is
       (W-C)+(T-A) = (T-C)-(A-W).
    report_change is true A-W minus reported interval. relative_clock is
    true T-C minus the recorded interval, excluding seconds within the minute.
    """
    return TAG+tag_latest-CALL[0] + relative_clock - (arrival-WATCH) - report_change

def analyze():
    seq=[PAGE,MOTHER,HOME,MISSED,CALL]
    record_interval=CALL[0]-PAGE[0]
    page_to_watch=WATCH-t(50)
    return dict(
        civil_entries=len(seq)+sum(map(len,PAIRS)),
        durations_s=[b-a for a,b in seq],
        gaps_s=[y[0]-x[1] for x,y in zip(seq,seq[1:])],
        four_attempts_shift_s=[relative_offset(p,i) for p,i in zip(PAIRS,(MOTHER,HOME))],
        shared_shift_s=joint_offset(),
        shared_shift_with_one_second_each_side=joint_offset(1),
        page_to_callback_s=record_interval,
        hearing_page_to_watch_s=page_to_watch,
        minimum_elapsed_error_s=record_interval-page_to_watch,
        equal_tolerance_each_report_s=(record_interval-page_to_watch+1)//2,
        min_error_if_both_rounded_to_nearest_minute_s=record_interval-page_to_watch-60,
        wrist_minus_phone_if_exact_2255_anywhere_in_call_s=[WATCH-CALL[1],WATCH-CALL[0]],
        secondary_delay_budget_s={
            name: [budget(arrival),budget(arrival,59)]
            for name,arrival in [('2335',t(95)),('2330',t(90))]},
        required_combined_relaxation_s_at_2335={
            str(d): max(0,d-budget(t(95),59)) for d in (0,30,60,90,120,180)},
    )

if __name__=='__main__':
    print(json.dumps(dict(citations_checked=verify(CITES),**analyze()),indent=2))

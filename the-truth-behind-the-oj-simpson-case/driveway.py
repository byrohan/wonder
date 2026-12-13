"""Do the two accounts of the phone call and the driveway refer to one instant?"""
import json
from itertools import product
from driver import CALL, CITES as DRIVER_CITES, t
from timing import Rule, conflicts, project, window
from evidence import verify

CITES = [
    ('gj_pt1',1503,1507,'5 minutes','within 1 to 5'),
    ('gj_pt2',3401,3416,'flashlight','waved','seconds after'),
    ('mar22',2363,2365,'two to three minutes'),
    ('mar22',2488,2506,'path meets the driveway','limousine','inside it','no'),
    ('mar28',1135,1168,'10:30','ten minutes'),
    ('mar28',1196,1218,'continued','approximately ten minutes'),
    ('mar28',1451,1461,'10:50','11:05'),
    ('mar28',2235,2271,'asked kato','minute or two','about fifteen'),
    ('mar28',4177,4190,'stopped before he got to the driveway'),
    ('mar28',4287,4291,'almost simultaneously'),
    ('mar28',4467,4477,"couldn't tell who it was"),
    ('nov19-96',2118,2142,'earthquake','two to three minutes'),
    ('nov19-96',2230,2256,'30 to 40 seconds','intersects the driveway','did you wave','no'),
    ('nov19-96',2278,2292,'10:40 to 10:50',"didn't look at a clock"),
    ('nov19-96',2336,2338,'limo still was outside'),
    ('nov19-96',2414,2438,'first time','gate'),
    ('nov20-96',1396,1402,'thirty seconds','10:54 and 30 seconds'),
    ('nov20-96',1414,1430,'intersects the driveway','last 30 seconds'),
    ('nov20-96',1506,1508,'how many seconds',"don't remember"),
    ('sep26',1699,1712,'very precise','10:51 to 10:52'),
]

def basic(park='bracket',kaelin='trial',link=0):
    # P = when Park first saw the light-haired person, D = Kaelin's
    # first view of the limousine. Their equality is a hypothesis.
    p = {'literal': (30,30), 'question': (42,42),
         'bracket': (30,42), 'during': (0,CALL[1]-CALL[0])}[park]
    k = {'trial': (120,180), 'early': (60,300)}[kaelin]
    out=[Rule('call_end','zero','C',CALL[1],CALL[1],'record'),
         Rule('park_first_to_end','P','C',*p,'Park'),
         Rule('hangup_to_limo','H','D',30,40,'Kaelin'),
         Rule('noise_to_hangup','N','H',*k,'Kaelin')]
    if link is not None:
        out.append(Rule('matched_crossing','D','P',-link,link,'link'))
    return out

def ferrara(pad=120):
    return [Rule('noise_precedes_discussion','N','B',0),
            Rule('discussion_to_hangup','B','H',600-pad,600+pad,'Ferrara'),
            Rule('hangup_label','zero','H',t(50)-pad,t(50)+pad,'Ferrara'),
            Rule('wait_for_callback','H','R',900-pad,900+pad,'Ferrara'),
            Rule('callback_label','zero','R',t(65)-pad,t(65)+pad,'Ferrara')]

def link_test(park,kaelin,link):
    rules=basic(park,kaelin,link)
    return {x:window(rules,x) for x in ('H','N')}

def analyze():
    base=basic()
    f=ferrara()
    combined=base+f
    # A clock displacement affects BOTH reported clock times, but neither
    # the conversation length nor time spent waiting between calls.
    alt=basic(link=None)+f[2:]
    offset=project(alt,'D','P')
    per_source={}
    for source in ('Park','Kaelin','Ferrara','record','link'):
        kept=[r for r in combined if r.source!=source]
        per_source[source]=window(kept,'N')
    return dict(
        selected_scenarios={f'{p}_{k}_{link}':link_test(p,k,link)
                            for p,k,link in product(('literal','question','bracket','during'),
                                                    ('trial','early'),(0,120,None))},
        minimal_conflicts=conflicts(combined),
        omit_one_group=per_source,
        full=window(combined,'N'),
        min_remaining_difference_between_durations_s={k:max(0,f[1].lo-basic(kaelin=k)[3].hi)
                                                     for k in ('trial','early')},
        park_minus_first_view_without_link_or_ferrara_duration_s=offset,
        minimum_symmetric_link_slack_for_hangup_label_s={
            p:max(0,project(basic(park=p,link=None)+[f[2]],'D','P')[0])
            for p in ('literal','question','bracket','during')},
        hangup_if_callback_wait_and_return_only=window(base+f[3:],'H'),
        equal_extra_slack_in_all_four_ferrara_estimates_to_fit_s=next(
            i for i in range(601) if project(base+ferrara(120+i),'zero','N') is not None),
        with_kaelin_own_clock_estimate=window(base+[Rule('estimate','zero','N',t(40),t(50))],'N'),
        first_sighting_cue_discrepancy_s=CALL[1]-30-t(54,30),
    )

if __name__=='__main__':
    print(json.dumps(dict(citations_checked=verify(DRIVER_CITES+CITES),**analyze()),indent=2))

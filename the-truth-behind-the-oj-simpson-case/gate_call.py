"""What time could the second Kaelin-Ferrara conversation have been interrupted?"""
import json
from evidence import verify
from flights import operations, OUT

CITES = [
    ('mar28',1451,1465,'10:50','11:05','five after'),
    ('mar28',1479,1487,'resumed','11:05','interrupted','ten minutes'),
    ('mar28',1502,1514,'call waiting on his line','other line','yes'),
    ('mar28',1851,1867,'second conversation','ten minutes','11:15','third conversation'),
    ('mar28',1882,1891,'11:25','estimates'),
    ('mar28',2240,2258,'certain','11:05','minute or two'),
    ('mar28',2274,2276,'11:05','approximation'),
    ('ph_jul05',4234,4240,'Rachel Ferrara'),
    ('ph_jul05',4495,4513,'called you back','11:05','could have been 11:15'),
    ('ph_jul05',4529,4545,'interrupted','ten minutes later','call waiting'),
    ('ph_jul05',4547,4557,'back on the line','That was O.J.'),
    ('mar22',3802,3817,'20 to 25','after the defendant left','11:15, 11:20','call waiting'),
    ('mar22',3828,3834,'11:40','O.J.'),
    ('kk_depo1',6000,6006,'10 or 15 minutes','longer','could have been'),
    ('kk_depo1',6035,6035,"didn't know where",'airport'),
    ('kk_depo1',6093,6099,'max','two minutes'),
    ('oj_depo3',444,457,'airport','pay phone','gate','American Airlines'),
    ('oj_depo3',1154,1173,'one phone call','coins',"don't recall",'credit card'),
    ('oj_depo3',1242,1265,'may have tried','your cell phone','might have','working'),
    ('mar28',7814,7820,'phone in the back',"didn't use",'No.'),
    ('nov20-96',2346,2356,'never looked directly','cell phone','No.'),
    ('nov25-96',3059,3064,"can't recall",'airport'),
    ('nov25-96',3074,3092,'attempted','phone records','not sure','connection'),
    ('nov25-96',3099,3106,'last person','pay phone at the airport','Yes.'),
    ('ph_jul05',1223,1225,'exited','11:15'),
    ('ph_jul05',1316,1318,'airport','11:35'),
    ('mar28',5471,5473,'ten after','fifteen after 11:00'),
    ('mar28',5668,5674,'11:35','American Airlines'),
    ('mar28',7826,7841,'by 11:35','10 minutes','a little bit longer'),
    ('mar28',7923,7933,'three, four minutes','11:38, 11:39','yes'),
    ('nov20-96',2270,2276,'11:15','11:30'),
    ('jul13',1920,1926,'Mr. Valerie','668','11:40'),
    ('jul13',1977,1984,'expected I would be the last','Mr. Simpson'),
    ('dec11-96',4014,4024,'11:30','668','using a pay phone','not at that time'),
    ('dec11-96',4066,4074,'about to board','O.J. Simpson'),
    ('oj_depo3',925,929,'airport','flashlight','everything all right','assuming'),
    ('oj_depo3',946,956,'noises','everything okay',"don't recall"),
    ('kk_depo1',6107,6125,'No questions, no','About the noises','Correct.'),
    ('nov25-96',3110,3110,'did you find anything'),
    ('nov25-96',3119,3130,"didn't mention the noises",'look around','said no'),
    ('oj_depo5',2665,2677,'did you find anything','never talked to him'),
    ('oj_depo5',2683,2696,'before you arrived','No.','Airfone'),
    ('nov25-96',6151,6167,'cab','tried to call'),
    ('gj_pt2',3497,3498,'overslept','shower'),
    ('ph_jul05',855,857,'overslept','shower'),
    ('mar28',4361,4361,'intercom','overslept','shower'),
    ('mar28',4387,4413,'voice','overslept','shower'),
    ('mar28',6662,6677,'television broadcasts','overslept','Yes.'),
    ('nov20-96',1842,1858,'intercom','overslept','shower',"Simpson's"),
    ('oj_depo3',1291,1302,'running late','shower','Absolutely not'),
    ('oj_depo8',3824,3849,'fighting sleep','deny','overslept','Correct'),
    ('nov25-96',2720,2727,'overslept','Totally'),
    ('ph_jul05',3258,3264,'asked if O.J. overslept','Redondo'),
    ('mar22',2827,2829,'oversleeping','or if he said it'),
    ('kk_depo1',5049,5050,'oversleep','driver said also'),
    ('nov19-96',2574,2590,'overslept','hearsay','sustained'),
    ('oj_depo2',11760,11770,'Did you oversleep','running late'),
    ('ph_jul05',4515,4527,'O.J. had told him','overslept','Chicago'),
    ('oj_depo3',1184,1209,'hot',"don't think so",'wet','shower','normally'),
    ('gj_pt2',3732,3743,"I'm hot",'could not see','air conditioning'),
    ('mar28',5587,5604,'two or three','air conditioning','again','No.'),
    ('nov20-96',2314,2340,'three or four','air conditioning','motor'),
    ('nov20-96',3906,3908,'hot','after','No.')
]

# All times are minutes after 23:00 local on June 12. The endpoints are
# scenarios, not confidence intervals. Zero transit or boarding time is
# deliberately generous to the gate-call account.
def window(earliest,depart,walk=0,reserve=0):
    if min(walk,reserve)<0: raise ValueError('negative buffer')
    return set(range(earliest+walk,depart-reserve+1))

def bounds(s):
    return [min(s),max(s)] if s else None

def scenarios(depart):
    cases={'minimum_using_departure_and_ten':20,'civil_curb':30,
           'criminal_curb':35,'criminal_last_seen_early':38,
           'criminal_last_seen_late':39}
    estimates={'Ferrara_early':15,'Ferrara_late_plus_ten':25,'Kaelin':40}
    for label,t in cases.items():
        for walk,reserve in [(0,0),(1,2),(2,3),(3,5)]:
            allowed=window(t,depart,walk,reserve)
            yield dict(start=label,walk=walk,reserve=reserve,possible=bounds(allowed),
                       distance_minutes={k:min((abs(v-x) for x in allowed),default=None)
                                         for k,v in estimates.items()})

def timing(depart):
    callbacks=range(15,21)
    click={s+d for s in callbacks for d in range(10,16)}
    drive={35-t for t in range(10,16)}
    return dict(flight_departure_after_2300=depart,park_implied_drive=bounds(drive),
                park_implied_minus_ten=bounds({d-10 for d in drive}),
                ferrara_change_to_reach_kaelin=40-(5+10),
                kaelin_implied_click=bounds(click),
                duration_to_match_kaelin=bounds({40-s for s in callbacks}),
                common_clock_shift_for_ferrara_to_match_kaelin=[
                    off for off in range(-60,61) if 5+off in callbacks and 15+off==40],
                scenarios=list(scenarios(depart)))

def run():
    n=verify(CITES)
    (depart,)=(v[0] for key,day,v in operations(keys=(OUT,)) if day==12)
    if depart.hour!=23 or depart.day!=12: raise ValueError('review departure convention')
    return dict(verified=n,**timing(depart.minute))
if __name__=='__main__': print(json.dumps(run(),indent=2))

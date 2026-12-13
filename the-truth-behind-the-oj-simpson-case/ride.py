"""Same bag, same ride? Who asked which question, and of whom?
This is a compatibility check on propositions. No credibility score.
"""
from itertools import product
from evidence import verify
import json

CITES=[
 ('rk_depo1',3459,3477,'black duffle bag','garment bag'),
 ('jul18',4595,4607,'videotape','black bag','shoulder','garment'),
 ('mar20',531,537,'travel bag','seized','myself'),
 ('oj_depo1',3747,3789,'Chicago','Vannatter','trunk','Rockingham','stayed in his car','missing'),
 ('jan13-97',959,978,'trunk','Parker Center','dropped it back'),
 ('dec09-96',4013,4023,'grip','travel bag'),
 ('dec09-96',5041,5047,'Parker Center',"passenger's floorboard"),
 ('nov01-96',1120,1139,'trunk','in Mr. Vannatter\'s car','I did not'),
 ('nov01-96',1161,1177,'no conversation','I never saw it'),
 ('dec09-96',5151,5163,'returned it to Rockingham',"That's correct"),
 ('dec10-96',616,638,'228','17:16:29','17:18:52','black grip','Yes, it was'),
 ('apr13',2556,2562,'black duffel',"don't recall"),
 ('jan13-97',979,989,"didn't ask",'5:30'),
 ('mar21',1924,1927,'voluntarily','search a bag'),
 ('dec09-96',5057,5079,'implied permission','personally asked','looked in the bag'),
 ('dec09-96',5089,5111,'clothing','identify each'),
 ('dec09-96',5135,5149,'cell phone','charger','recall seeing'),
 ('oj-stmnt',517,525,'black bag','brought a bag'),
 ('dec09-96',3831,3857,'back seat','another detective','night before','burger','I did not','Lange'),
 ('jan13-97',1035,1045,'another officer','whereabouts','hamburger','I told'),
 ('oj-stmnt',28,30,'13:35','Parker Center'),
 ('oj-stmnt',456,464,'burger','Bronco'),
 ('oj_depo9',1072,1098,'LAPD','Chicago','questions'),
 ('oj_depo9',1125,1161,'9:30','10:45','phone','Home'),
 ('jan13-97',1084,1110,'third officer','constantly','you guys',"in a bit"),
 ('dec09-96',4107,4145,"didn't ask",'statement','never asked'),
 ('dec09-96',4155,4159,'myself or Lange'),
 ('dec09-96',4229,4243,'tape','answered','questioning','thought had happened'),
 ('oj-stmnt',740,751,'What do you think happened','Every time I ask','a bit','answers'),
 ('oj_depo1',3199,3203,'many occasions','investigating'),
 ('oj_depo5',2429,2433,'Everyone','asked'),
 ('feb16',517,531,'Phillips','6:05','five minutes','residence','stipulated'),
 ('feb16',543,563,'upset','talk to Arnelle','phone back'),
 ('feb16',621,639,'when','how','where','No.'),
 ('jul10',1634,1658,'called the house','detectives'),
 ('jul10',1682,1701,'passed over','what was going on','Sustained'),
 ('jul10',4526,4549,'received a call','before','Yes'),
 ('jul10',4794,4806,'6:05','Chicago','could have happened'),
 ('jan13-97',786,813,'calling my house','Everybody I called','specifically')
]

def placements():
    # Snapshot A is initial loading, B the trip, C later at the station.
    # Require Simpson's loading report and the detective's ride report.
    choices=['trunk','front floor']
    return [dict(stages=loc,changes=sum(x!=y for x,y in zip(loc,loc[1:])))
            for loc in product(choices,repeat=3)
            if loc[0]=='trunk' and loc[1]=='front floor']

def recipients():
    # "They" on the ride could refer to either or both detectives.
    # "Every time" could be general or a literal universal about both.
    # For each topic keep only cases consistent with Vannatter's denial.
    def feasible(strict):
        return [dict(vannatter=v,other=o) for v,o in product([False,True],repeat=2)
                if not v and ((v and o) if strict else (v or o))]
    return dict(either=feasible(False),both=feasible(True))

def notification():
    # O is the outgoing police call and I a call into the house.
    # If the handoff was on O, did I occur before it or after?
    cases=[]
    for first,handed in product(['I','O'],repeat=2):
        cases.append(dict(first=first,handoff=handed,phillips_handoff=(handed=='O'),
                          recalled_first=(first=='I'),same_as_recalled=(handed==first)))
    return cases
def run():
    return dict(verified=verify(CITES),bag=placements(),ride=recipients(),calls=notification())
if __name__=='__main__':print(json.dumps(run(),indent=2))

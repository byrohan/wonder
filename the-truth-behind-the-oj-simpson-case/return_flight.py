"""Disentangle the passenger flight, bag and conflicting clothing testimony."""
import json
from flights import operations,wall,mins,BACK,URL
from evidence import verify
CITES=[
 ('jul13',5163,5165,'1691','Yes, I did.'),
 ('jul13',5229,5243,'Stone-washed','pants','seat next to mine'),
 ('jul13',6222,6225,'1691','June 13th','9D','Yes, I am'),
 ('jul13',4748,4751,'9:15','Yes.'),
 ('jul13',5532,5553,'first','plane','No, I did not'),
 ('nov25-96',5973,5974,'9:15 flight'),
 ('mar29',4198,4204,'golf bag','1103 LAX'),
 ('mar29',4240,4242,'0921','13th of June'),
 ('mar29',4785,4805,'ORD','9:21','LAX'),
 ('jan08-97',2216,2237,'Merrill','golf bag','missed him by about five minutes'),
 ('jan08-97',2246,2262,'a plane that left just after his','baggage ticket number'),
 ('jul18',3444,3449,"around 12:00 o'clock"),
 ('oj_depo7',7259,7283,'changed before I left the hotel','black pants','Yes.'),
 ('nov25-96',6115,6128,'could have done it on the airplane','hotel room'),
 ('nov25-96',6396,6422,'white shirt and dark pants','there, I did not'),
 ('nov25-96',6438,6449,'changed at the hotel room','228'),
 ('dec05-96',2026,2038,'Raymond David Kilduff'),
 ('dec05-96',2118,2124,'on the bench','blue jeans','Correct.'),
 ('dec05-96',2274,2286,'Mark Partridge'),
 ('dec05-96',2348,2366,'stone-washed blue-jeans','loafers'),
 ('dec05-96',2384,2386,'both shirt and pants','Yes.'),
 ('dec05-96',2404,2426,"can't be certain","didn't see him do that"),
 ('jan21-97',2896,2901,'blue jeans','airplane'),
 ('jan13-97',649,654,'to Chicago','stone-washed jeans'),
 ('ph_jul05',1199,1205,'stone wash','blue jeans'),
 ('jul13',2010,2015,'either khaki or light blue'),
 ('dec11-96',4098,4104,'khaki cotton','Valerie'),
 ('dec11-96',5030,5046,'light colored, tan','not jeans.'),
 ('dec05-96',1170,1180,'picked him up at the airport','blue jeans'),
 ('mar17',1663,1665,'handcuff','No.'),
 ('mar17',1697,1710,'detain','let me know'),
 ('jul18',3437,3446,'hook him up or cuff him','Vannatter'),
 ('jul18',4548,4561,'either one','interpreted'),
 ('dec09-96',3785,3787,'Officer Thompson','I did not')]
PERSON=('1691','ORD','LAX')
# A single transition from jeans to dark trousers after the flight to Chicago.
# 0 before leaving hotel, 1 after bench, 2 after boarding, 3 after deplaning,
# 4 still jeans at the home. No times are imputed to changing.
def transitions():
    # Values are observation indices and a Boolean (in jeans).
    reported={'Simpson_deposition':(0,False),'Kilduff':(0,True),
              'Partridge_boarding':(1,True),'Partridge_exit_uncertain':(2,True),
              'Simpson_at_home':(3,False)}
    return {k:[w for w,(event,jeans) in reported.items() if (event<k)!=jeans] for k in range(5)}

def compare(planes):
    (dep,arr,planned)=planes[PERSON]
    (bagdep,bagarr,_)=planes[BACK]
    ordered=sorted((ts[0],key[0]) for key,ts in planes.items())
    tag=wall(13,921,'ORD')
    noon=wall(13,1200,'LAX')
    return dict(american_ord_lax=len(ordered),operations_local={
        k[0]:[v.isoformat() for v in planes[k][:2]] for k in (PERSON,BACK)},
        next_american_departure_after_1691=next(n for d,n in ordered if d>dep),
        gate_minutes=mins(arr,dep),arrival_vs_schedule=mins(arr,planned),
        tag_minus_passenger_departure_min=mins(tag,dep),
        bag_departure_minus_tag_min=mins(bagdep,tag),
        difference_gate_arrivals=mins(bagarr,arr),
        hypothetical_home_time_minus_gate_min={
            delta:dict(passenger=mins(noon,arr)+delta,bag_flight=mins(noon,bagarr)+delta)
            for delta in [-30,-15,0,15,30]},
        incompatible_observations_by_transition=transitions())
if __name__=='__main__':
    r=compare({key:ts for key,d,ts in operations(route_day=('ORD','LAX',13))})
    print(json.dumps(dict(source=URL,verified=verify(CITES),**r),indent=2))

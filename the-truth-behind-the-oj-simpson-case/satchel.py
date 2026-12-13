"""Reconstruct relative locations without assuming any exhibit is genuine or false."""
import json
from itertools import product
from evidence import verify

CITES = [
    ('oj_depo3',869,870,'white golf ball bag','another bluish bag','Behind the Bentley'),
    ('oj_depo2',8964,8982,'picked up two bags','white bag','Four things'),
    ('oj_depo2',8984,9000,'front door','then I went into the kitchen','white ball bag'),
    ('oj_depo2',9038,9044,'white bag','Right inside the front door'),
    ('oj_depo2',9054,9076,'before you went into the house','bluish','outside the front door','with my grip'),
    ('oj_depo3',749,762,'dropped your items','then went into the kitchen','golf bag'),
    ('kk_depo1',5376,5418,'taillights of the Bentley','25 feet','after he left the kitchen','maybe black'),
    ('kk_depo1',5555,5569,'Exhibit 26','This is not it? A: No'),
    ('kk_depo2',2633,2655,'came back out','same knapsack','I never saw it again',"don't remember seeing him pick it up"),
    ('nov19-96',2860,2866,'saw that the duffel bag was still there','outside the house'),
    ('nov19-96',2890,2908,'still there',"I'll get that",'never saw what happened'),
    ('nov19-96',2912,2930,'Exhibit 899','behind the Bentley? A. No.','ever seen this bag before? A. No'),
    ('nov19-96',6011,6013,'after you left the kitchen','duffel bag','A. Yes.'),
    ('nov19-96',6069,6079,'got into the limo','I thought I did'),
    ('mar28',5217,5244,"I don't remember",'offered to go get the bag','and get it? A: Yes'),
    ('nov20-96',2120,2156,'Where he put it','from a distance','Exhibit 899','A. No','bluish bag'),
    ('nov20-96',3134,3174,'Exhibit 899',"not the bag I saw","I told them"),
    ('nov20-96',3438,3464,'two duffel bags','garment bag','little off'),
    ('nov20-96',4210,4290,'two days after','other cars',"no, no, no",'pictures','A. No.'),
    ('nov25-96',2774,2816,'Two pieces','Not no, no',"if I got it"),
    ('nov25-96',2822,2840,'Exhibit 899','tag','near the Bentley','I believe so'),
    ('nov25-96',2859,2869,"can't say a thousand percent",'pretty sure'),
    ('nov25-96',2903,2910,'looks like','balls and a Windbreaker'),
    ('nov25-96',2949,2964,'fifth bag','blue bag','four pieces'),
    ('jan21-97',2767,2777,'showed this bag','ringer bag')
]

BAGS=('white','bluish')
def locations(moved,extra=False,returned=()):
    behind=set(BAGS)-set(moved)
    if extra: behind.add('other')
    return behind | set(returned)

def cases():
    # Physical state immediately after the same kitchen visit, before any pickup.
    # Only model observations of something behind the car. Ignore color, size,
    # the words attributed to Simpson and every later exhibit identification.
    rows=[]
    for white,blue,extra,back in product([False,True],repeat=4):
        moved={b for b,f in zip(BAGS,(white,blue)) if f}
        if back and not moved:continue
        # Model any return of one previously moved item as a single possibility.
        final=locations(moved,extra,sorted(moved)[:int(back)])
        rows.append(dict(white_at_entry_before=white,blue_at_entry_before=blue,
                         additional_item=extra,unreported_return=back,
                         compatible_with_sighting=bool(final)))
    return rows

def identify():
    # Conditional on the same referent, an actual binary identity, and no lapse.
    # Scores count conflicting recollections, not independent votes.
    says={'Simpson_qualified':True,'Kaelin':False,'Park':False}
    return {str(t):[name for name,v in says.items() if t!=v] for t in [True,False]}

if __name__=='__main__':
    print(json.dumps(dict(checked=verify(CITES),location_cases=cases(),
                          identity_conflicts_if_899_is_the_item=identify(),
                          warning='Some witnesses could be mistaken. No inference of contents, substitution or motive.'),
                     indent=2))

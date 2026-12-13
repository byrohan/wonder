"""Calendar and arrival-time controls for testimony about a different weekend."""
import json
from datetime import date, timedelta
from evidence import verify

CITES=[
 ('oj-stmnt',761,764,'christening','3:30'),
 ('oj_depo4',7353,7361,'Laguna','before Mother','christening'),
 ('oj_depo9',5351,5363,"Mother's Day 1994","Was A.C there","I don't believe so"),
 ('oj_depo9',5375,5378,"Mother's Day",'Saturday'),
 ('oj_depo9',5409,5427,'Saturday','4:00 a.m.','christening or first communion'),
 ('oj_depo9',5535,5569,'New York','Hertz','May 21-22'),
 ('db_depo1',6231,6250,'May 7th, 1994','first Holy Communion'),
 ('db_depo1',6459,6479,'recital','June 12th, 1994'),
 ('nov22-96',2922,2938,"Mother's Day",'Friday','5:30, 6','Saturday'),
 ('nov22-96',3252,3266,'Four days','May 14','that week','Holy Communion','missed'),
 ('jan10-97',3580,3599,"Mother's Day",'3 in the morning','Laguna','first communion'),
 ('jan13-97',94,102,'missed','dance recital','Hertz'),
 ('jan13-97',1126,1127,'Laguna','recital',"Mother's Day",'4 in the morning'),
 ('ac_depo3',5288,5302,'May 1994',"Mother's Day",'Laguna','night before'),
 ('ac_depo3',5314,5336,'condo','parents','when I got there'),
 ('ac_depo3',5338,5348,'late morning','45 minutes'),
 ('ac_depo3',5390,5398,'joke','drove over to the Browns','met them'),
 ('ac_depo3',5550,5552,'May 8th, 1994','over'),
 ('ac_depo4',1123,1135,'45 minutes','May 8','spoke about it'),
 ('ac_depo4',1193,1203,'Laguna condo','sitting next to each other'),
 ('ac_depo4',4766,4770,'considering','May 8'),
 ('oj_depo9',5590,5614,'Saturday','official two nights later')
]
def calendar():
    mothers=date(1994,5,8)
    events={'laguna':date(1994,5,7),'mothers_day':mothers,
            'other_family_event':date(1994,5,14),'recital':date(1994,6,12)}
    return {k:dict(day=d.isoformat(),weekday=d.isoweekday(),delta_from_sunday=(d-mothers).days)
            for k,d in events.items()}

def overlap(minutes):
    # Point agreed to in the deposition vs trial range. Broaden both equally.
    lower=max(240-minutes,330-minutes)
    upper=min(240+minutes,360+minutes)
    return [lower,upper] if lower<=upper else None

def run():
    return dict(verified=verify(CITES),events=calendar(),
                four_days_after_mothers_day=(date(1994,5,8)+timedelta(days=4)).isoformat(),
                arrival_overlap_minutes_from_midnight={i:overlap(i) for i in (0,30,44,45,60)},
                min_common_tolerance_minutes=next(i for i in range(121) if overlap(i)))
if __name__=='__main__':print(json.dumps(run(),indent=2))

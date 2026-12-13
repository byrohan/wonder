"""Match the two references to Lomita. Quantify the lag without inferring a caller's location."""
from evidence import verify
import json

CITES = [
    ('oj_depo3',6913,6932,'two or three weeks',"hadn't heard","That's correct"),
    ('oj_depo3',6934,6945,'message machine',"I'll be back in town"),
    ('oj_depo3',6960,6970,'Lomita','7:32','Exhibit 40',"don't recognize","could very well be"),
    ('oj_depo3',6972,6997,'unattached','Possibly','Yes.Yes.'),
    ('oj_depo3',6999,7003,'call you back','Never heard back','No.'),
    ('nov22-96',5917,5931,'Stockdale','7:32','message','words to that effect'),
    ('nov22-96',5949,5957,"don't think Gretchen knew","wasn't referring"),
    ('nov22-96',5983,5989,'few weeks previous','left me a message','returning her call'),
    ('aug08-09',2751,2757,'Stockdale','402'),
    ('aug08-09',2801,2805,'restaurant','date with Paula'),
    ('aug08-09',2822,2836,'Paula','Sustained','Nicole','periodically'),
    ('aug08-09',2877,2895,'13th','answering service','from the Defendant'),
    ('aug08-09',2896,2908,'independent check','No.','7:35','Yes, it did'),
    ('aug08-09',2909,2930,'daily','unattached','Monday night','appears close','verbatim'),
    ('aug08-09',2934,2948,'Save','answering','computer or disk'),
    ('aug08-09',2956,2972,'copy','mailed','regular size cassette','20th'),
    ('aug08-09',2993,3002,'Pavelic','possession','Defense'),
    ('aug08-09',3017,3032,'another copy','taped over','Prestige voice mail','Lomita'),
    ('aug08-09',3052,3054,'microcassette','regular size'),
    ('aug08-09',3072,3084,'same time','extra copy','No.'),
    ('aug08-09',3085,3099,'report','only copy','incorrect'),
    ('aug08-09',3172,3187,'Before I received','telephone','I believe','one you made yourself'),
    ('aug08-09',3188,3203,'only copy','September','March or April','approximately five months'),
    ('aug08-09',3220,3228,"can't recall","it wasn't the only copy"),
    ('aug03',2388,2402,'7:35','original telephone mini cassette','led to believe'),
    ('oj_depo3',7178,7189,'Saturday','Monday or Tuesday','San Diego','Thursday'),
    ('oj_depo5',1254,1263,'evening','another golf game','reservation'),
    ('cr_depo1',5498,5503,'back','Wednesday','dinner'),
    ('jan13-97',490,503,'Wednesday night','San Diego','San Francisco')
]

def possible_lags(start=32, end=35):
    # Assume truncated whole minutes on both displays within a single hour.
    return {60*(end-start)+b-a for a in range(60) for b in range(60)}

def required_correction(cap, lo=0):
    """The service stamp minus the call record equals elapsed time plus clock difference."""
    if lo<0 or cap<lo:
        raise ValueError('elapsed times must be ordered and nonnegative')
    lag=possible_lags()
    return max(0, min(lag)-cap, lo-max(lag))

def contact_histories():
    # Consider a contact before the last conversation, one between the
    # conversation and Sunday, or none. Conditional language is deliberate.
    out=[]
    for msg in ('none','earlier','intervening'):
        out.append(dict(message=msg, january_no_contact_since=(msg!='intervening'),
                        november_returning_message=(msg!='none'),
                        november_returning_newer_message=(msg=='intervening')))
    return out

def run():
    lag=possible_lags()
    return dict(verified=verify(CITES),displayed_minutes=['19:32','19:35'],
                possible_differences_s=[min(lag),max(lag)],
                required_relative_correction_by_max_lag_s={n:required_correction(n)
                     for n in [0,30,60,90,120,121,180,239]},
                minimum_equal_error_budget_s=(min(lag)+1)//2,
                contact_histories=contact_histories())
if __name__=='__main__':print(json.dumps(run(),indent=2))

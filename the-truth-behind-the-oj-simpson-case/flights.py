"""Independently reconstruct two reported flight operations. No passenger data."""
import bz2
import csv
import json
from datetime import datetime, timedelta, timezone
from urllib.request import Request, urlopen
from zoneinfo import ZoneInfo
from archive import CACHE, sha
from evidence import verify

URL = 'https://dataverse.harvard.edu/api/access/datafile/1374998'
DIGEST = '132a3c85e7823818c7eed857744fd8b09003d9eca26e987997d13b79ff44da10'
CITES = [
    ('mar29', 4185, 4246, 'flight 668', '1103 LAX', 'June 13th', '2332', '0921'),
    ('mar29', 4816, 4854, '1062', 'ORD AA 668', '11:32 on June 13th', 'LAX'),
    ('mar29', 4881, 4917, 'minutes off', 'I have no idea'),
    ('jul12', 4410, 4444, '1242', '12 June', '668', 'LAX to ORD'),
    ('jul12', 4445, 4463, '0645', 'O656', '10:33', '2345', '4:33', '4:41'),
    ('jul13', 3388, 3395, '5:34', 'Chicago time'),
    ('jul13', 3886, 3897, 'five days before', '5:34'),
    ('jul13', 3491, 3495, 'seven to 10 minutes'),
    ('jul13', 3554, 3559, '10 minutes'),
    ('jul10', 4773, 4801, 'GTE', '6:05', '5 minutes', 'Chicago'),
    ('dec11-96', 5966, 5972, 'June 12', '668', '11:45'),
    ('oj_depo8', 4114, 4164, "guessing", 'no idea what time'),
]
ZONES = {'LAX': ZoneInfo('America/Los_Angeles'), 'ORD': ZoneInfo('America/Chicago')}
UTC = timezone.utc
MIN = timedelta(minutes=1)
OUT = ('668','LAX','ORD')
BACK = ('1103','ORD','LAX')

def file():
    CACHE.mkdir(exist_ok=True, parents=True)
    path = CACHE / '1994.csv.bz2'
    if not path.exists():
        req = Request(URL, headers={'User-Agent':'PublicTranscriptTimingStudy/1.0 (research, cached, serial downloads)'})
        with urlopen(req, timeout=180) as r:
            payload = r.read(51_123_888)
        if sha(payload) != DIGEST:
            raise ValueError("Unexpected download, see the data DOI and SHA-256")
        path.write_bytes(payload)
    if sha(path.read_bytes()) != DIGEST:
        raise ValueError('Unexpected flight file checksum')
    return path

def wall(day, hhmm, airport):
    """An HHMM on the stated local date. 2400 means the next midnight."""
    h, m = divmod(int(hhmm), 100)
    if not (0 <= m < 60 and (0 <= h < 24 or (h,m)==(24,0))):
        raise ValueError(hhmm)
    return datetime(1994, 6, day, tzinfo=ZONES[airport]) + (60*h+m)*MIN

def operations(keys=(OUT, BACK), *, route_day=None):
    with bz2.open(file(), 'rt', encoding='ascii', newline='') as src:
        hdr = next(csv.reader(src))
        for line in src:
            if not line.startswith('1994,6,') or ',AA,' not in line:
                continue
            row = dict(zip(hdr, next(csv.reader([line])), strict=True))
            key = (row['FlightNum'], row['Origin'], row['Dest'])
            if route_day is not None:
                origin,dest,day_filter = route_day
                if key[1:]!=(origin,dest) or int(row["DayofMonth"])!=day_filter: continue
            elif key not in keys:
                continue
            if row['Cancelled'] != '0' or row['Diverted'] != '0':
                raise ValueError(f'check operation status {key}, day {row["DayofMonth"]}')
            day = int(row['DayofMonth'])
            sched = wall(day, row['CRSDepTime'], key[1])
            depart = sched + int(row['DepDelay'])*MIN
            arrive = (depart + int(row['ActualElapsedTime'])*MIN).astimezone(ZONES[key[2]])
            plan = (sched + int(row['CRSElapsedTime'])*MIN).astimezone(ZONES[key[2]])
            for t, k in [(depart,'DepTime'),(arrive,'ArrTime'),(plan,'CRSArrTime')]:
                if int(t.strftime('%H%M')) != int(row[k]) % 2400:
                    raise ValueError((day, k, t, row[k]))
            if (arrive - plan) != int(row['ArrDelay'])*MIN:
                raise ValueError('Arrival mismatch')
            yield key, day, (depart, arrive, plan)

def mins(a,b):
    return round((a.astimezone(UTC)-b.astimezone(UTC))/MIN)

def analyze(records):
    rec = {}
    for key, day, values in records:
        if (key,day) in rec:
            raise ValueError('duplicate')
        rec[key,day] = values
    dep, arr, sched = rec[OUT,12]
    ret, home, _ = rec[BACK,13]
    tag = wall(13,2332,'LAX')
    ret_tag = wall(13,921,'ORD')
    call = wall(13,605,'LAX')
    # These two July 12 readings were tentative. Do not substitute a gate time for touchdown.
    touchdown = datetime(1994,6,13,10,33,tzinfo=UTC)
    pilot_local = wall(13,441,'ORD')
    greeter = wall(13,534,'ORD')
    month = [(d, ts) for (key,d), ts in rec.items() if key==OUT]
    def matches(tol):
        def diff(a,b):
            return abs((mins(a,b)+720)%1440-720)
        return sorted(d for d,(a,b,_) in month if diff(a,dep)<=tol and diff(b,arr)<=tol)
    return dict(
        operations_checked=len(rec),
        outbound_local=[dep.isoformat(),arr.isoformat()],
        outbound_utc=[v.astimezone(UTC).isoformat() for v in (dep,arr)],
        return_local=[ret.isoformat(),home.isoformat()],
        scheduled_arrival=sched.isoformat(),
        gate_minus_pilot_local_min=mins(arr,pilot_local),
        gate_minus_tentative_touchdown_min=mins(arr,touchdown),
        gate_minus_greeter_min=mins(arr,greeter),
        schedule_minus_greeter_min=mins(sched,greeter),
        june_outbounds=len(month),
        june_departure_days_matching_both_gate_times_within_min={k:matches(k) for k in (0,1,2,5)},
        departure_next_day=[t.isoformat() for t in rec[OUT,13][:2]],
        june_13_outbound_tag_to_june_12_departure_min=mins(dep,tag),
        same_tag_if_previous_date_to_departure_min=mins(dep,tag-timedelta(days=1)),
        june_13_outbound_tag_to_june_13_departure_min=mins(rec[OUT,13][0],tag),
        june_13_return_tag_to_departure_min=mins(ret,ret_tag),
        june_12_flight_gate_arrival_to_return_tag_min=mins(ret_tag,arr),
        june_13_flight_gate_arrival_to_return_tag_min=mins(ret_tag,rec[OUT,13][1]),
        gate_arrival_to_LA_call_min=mins(call,arr),
        LA_call_to_return_tag_min=mins(ret_tag,call),
        conditional_remainder_before_call_after_10min_bags_and_7_to_10min_drive=[mins(call,arr)-20, mins(call,arr)-17],
    )

if __name__ == '__main__':
    print(json.dumps(dict(citations_checked=verify(CITES), **analyze(operations())), indent=2))

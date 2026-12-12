"""Necessary travel-time bounds relative to two January 2017 contact fixes."""
from datetime import datetime,timedelta
from stripcheck import *
from shapely import Polygon,Point
import re,math
def compare():
    parsed=[]
    for r in contacts():
        m=re.search(r'_(201[4567]\d{4})_(\d{6})_',r['ACOUSTIC_S'])
        if not m:continue
        file=datetime.strptime(m[1]+m[2],'%Y%m%d%H%M%S')
        matches={}
        for order in ['%d/%m','%m/%d']:
            for fmt in ['/%Y %I:%M %p','/%Y %I:%M:%S %p']:
                try:
                    guess=datetime.strptime(r['TIME'],order+fmt)
                except ValueError:continue
                if guess.date()==file.date():matches[order]=guess
        assert matches
        when=list(matches.values())[0]
        parsed.append(dict(contact=r['CONTACT_RE'],file_timestamp=file,contact_timestamp=when,
                           order='either' if len(matches)==2 else 'DM' if '%d/%m' in matches else 'MD',
                           elapsed_s=int((when-file).total_seconds())))
    export('file_times',parsed)
    print('n, span in seconds',len(parsed),min(x['elapsed_s'] for x in parsed),max(x['elapsed_s'] for x in parsed))
    return {p['contact']:p for p in parsed}
def pointdist(pt):
    # Densify each edge in UTM, transform to the contact's true-distance projection.
    box=np.concatenate([np.linspace(x,y,1001) for x,y in zip(BOX,np.roll(BOX,-1,axis=0))])
    geoloc=BACK.transform(*box.T)
    return Point(0,0).distance(Polygon(np.c_[local(*pt).transform(*geoloc)]))
def bounds():
    info=compare()
    rows=[]
    for r in contacts():
        name=r['CONTACT_RE']
        if name not in ['FE0194','FE0196']:continue
        d=pointdist(r['lonlat'])
        report=info[name]
        c=report['contact_timestamp']
        for swath,pad in [(1000,0),(1100,200),(1100,1000),(1500,3000)]:
            travel=max(0,d-r['RANGE_CONT']-swath-pad)
            # Treat contact times as rounded OR truncated. Enlarge possible interval by a minute either side.
            span=report['elapsed_s']+60
            required=travel/span*3600/1852
            for knots in [3.6,4.5,5,6]:
                secs=travel/(1852*knots)*3600
                end=c+timedelta(seconds=60-secs)
                begin=c+timedelta(seconds=secs-60)
                rows.append(dict(contact=name,distance_m=round(d,3),reported_range_m=round(r['RANGE_CONT'],3),
                    swath_halfwidth_m=swath,extra_m=pad,file_to_contact_s=report['elapsed_s'],
                    file_minimum_knots=round(required,3),speed_knots=knots,travel_min=round(secs/60,2),
                    preceding_at_latest=end.replace(microsecond=0)+timedelta(seconds=1),
                    following_at_earliest=begin.replace(microsecond=0),
                    remaining_shortfall_m=round(travel-span*knots*1852/3600,2)))
    export('time_bounds',rows)
    import pandas as pd
    print(pd.DataFrame(rows).query('speed_knots==3.6').to_string(index=False))
if __name__=='__main__':bounds()

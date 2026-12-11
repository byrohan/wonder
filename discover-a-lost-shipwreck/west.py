"""Is the strongest added cross-year pairing supported by distinct acquisitions?"""
import json
import numpy as np
import shapely as sh
import pandas as pd

from fetch import CACHE,get
from inventories import xy
from acoustic import BASE
from echoes import extract_bs
from substrate import classes,legend,download
from repeat import sample,match,remote,consistent,surroundings,describe

PAIR=['KRY14_04','KRY23_01']


def tracks(s):
    n,key=(17,'SURVEY_NAM') if s==PAIR[0] else (8,'SURVEYID')
    url=BASE+f'TracklinesFeatureService/MapServer/{n}/query'
    params=dict(where=f"{key} LIKE '{s}%'",outFields=key+',HEADING',returnGeometry='true',
                outSR=32629,f='json',maxAllowableOffset=2)
    a=get('tracks-'+s+'.json',url,params)
    lines=json.loads(a.read_bytes())['features']
    return [sh.MultiLineString(r['geometry']['paths']) for r in lines]


def main():
    d=match(sample(PAIR))
    print('pair statistics',describe(d))
    q=consistent(remote(d)).iloc[0]
    print('centre separation, axis difference and inventory distance',
          np.round([q.delta,q.axis_error,q.dm],3))
    surroundings(q)
    p=sh.Point(q.x,q.y)
    for s,k in zip(PAIR,[q['rank'],q.rank2]):
        t=pd.read_csv(CACHE/(s+'.csv')).sort_values('score',ascending=False,
                                                   kind='stable').reset_index(drop=True)
        row=t.iloc[[int(k)-1]]
        print(s,'depth, length, beam, high-pass relief, cell size',
              np.round(row[['depth','length','beam','hi','cell']].values[0],3))
        lines=tracks(s)
        print('lines and minimum distance',len(lines),round(min(sh.distance(lines,p)),2))
        a=extract_bs(s,row)
        if str(int(k)-1) not in a:
            print('No backscatter coverage')
            continue
        z=a[str(int(k)-1)]
        r=np.hypot(*np.ogrid[-90:91,-90:91])*2.5
        for label,m in [('core',r<25),('ring',(r>100)&(r<160))]:
            print(label,'coverage and 2/50/98%',np.round([np.isfinite(z[m]).mean(),
                  *np.nanpercentile(z[m],[2,50,98])],3))
    c=(np.round(np.array([q.x,q.y])/10000)*10000).astype(int)
    fn=download(6,c)
    print('substrate',classes(fn,legend(),c,d.loc[[q.name]]).category.iloc[0])


if __name__=='__main__':
    main()

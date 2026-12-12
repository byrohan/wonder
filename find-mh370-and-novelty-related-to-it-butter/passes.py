"""NASA CMR candidate DNB acquisition windows at the daily tile."""
from night import *
import json
from shapely.geometry import Polygon,Point
CMR='https://cmr.earthdata.nasa.gov/search/granules.json'
def acquire():
    results=[]
    for year in range(2013,2017):
        out=ROOT/f'granules{year}.json'
        if not out.exists():
            entries=[]
            for page in range(1,8):
                time.sleep(2.5)
                r=requests.get(CMR,params=dict(short_name='VNP02DNB',temporal=f'{year}-01-01T00:00:00Z,{year}-12-31T23:59:59Z',bounding_box='85.5,-40.5,90,-36',page_size=1000,page_num=page,sort_key='start_date'),timeout=120)
                r.raise_for_status()
                rows=r.json()['feed']['entry']
                print(year,page,len(rows),r.headers.get('CMR-Hits'),flush=True)
                for x in rows:
                    if 14<=int(x['time_start'][11:13])<=23:
                        entries.append({k:x[k]for k in ['title','time_start','time_end','polygons']})
                if len(rows)<1000:break
            else:raise RuntimeError(year)
            out.write_text(json.dumps(entries))
        results.extend(json.loads(out.read_text()))
    return results
def by_day():
    d={}
    for row in acquire():
        day=row['time_start'][:10]
        t=int(row['time_start'][11:13])+int(row['time_start'][14:16])/60+.05
        for poly in row['polygons']:
            xy=np.fromstring(poly[0],sep=' ').reshape(-1,2)[:,::-1]
            d.setdefault(day,[]).append((t,Polygon(xy),row['time_start'],row['title']))
    return d
if __name__=='__main__':
    d=by_day()
    counts=[]
    for k in sorted(d):
        times=[p[2][11:16] for p in d[k] if p[1].covers(Point(87.8279,-37.94154))]
        counts.append(dict(date=k,n=len(times),possible_UTC_starts='|'.join(times)))
    print(len(d),np.bincount([q['n']for q in counts]))
    export('dnb_times',counts)

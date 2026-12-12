"""Independent check with 2018 public hourly ship positions. No source scripts executed."""
import json
from contacts import public
from passes import CMR,Polygon,Point
from beacon import *
from collections import defaultdict
CAP='https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/sources/caption-phases.json'
H='f9b9271da2a52400f8ec4c2b5150454d32a45ffb79de80aed3ad1fb0c470415b'
def ship():
    d=json.loads(public('night/captions.json',CAP,H).read_text())
    s=[(datetime.fromisoformat(p['utc']),p['lon'],p['lat']) for trip in d['trips'] if trip['ship']=='SEABED CONSTRUCTOR' for p in trip['points']]
    return {p[:1][0]:(p[1],p[2]) for p in s}
def evening():
    p=ROOT/'night2018.json'
    if not p.exists():
        out=[]
        for idx in range(1,5):
            q=dict(short_name='VNP02DNB',temporal='2018-01-19T00:00:00Z,2018-06-30T23:59:59Z',bounding_box='85.5,-40.5,103.5,-27',page_size=1000,page_num=idx,sort_key='start_date')
            r=requests.get(CMR,params=q,timeout=90)
            r.raise_for_status()
            a=r.json()['feed']['entry']
            out.extend({k:v[k] for k in ['time_start','title','polygons']}for v in a if 14<=int(v['time_start'][11:13])<23)
            print('CMR',idx,len(a),len(out),flush=True)
            if len(a)<1000:break
            time.sleep(3)
        p.write_text(json.dumps(out))
    return json.loads(p.read_text())
def candidates():
    fixes=ship()
    picks=defaultdict(list)
    for r in evening():
        when=datetime.fromisoformat(r['time_start'][:19])+timedelta(minutes=3)
        h=when.replace(minute=0,second=0)
        if h not in fixes or h+timedelta(hours=1) not in fixes:continue
        start,end=np.array([fixes[h],fixes[h+timedelta(hours=1)]])
        x,y=start+(end-start)*when.minute/60
        if not(85.5<x<103.5 and -40.5<y<-27):continue
        if sep(*start,*end)>50:continue
        for poly in r['polygons']:
            xy=np.fromstring(poly[0],sep=' ').reshape(-1,2)[:,::-1]
            region=Polygon(xy)
            if not region.covers(Point(x,y)):continue
            code=f'{int((90-y)//4.5)}_{int((x+180)//4.5)}'
            k=str(h.date())
            picks[k].append(dict(date=k,tile=code,time=when,lon=x,lat=y,title=r['title']))
    return picks
def images(data):
    rows=[]
    for day,c in sorted(data.items()):
        for tile in sorted(set(w['tile']for w in c)):
            p=png(day,tile)
            if not p.exists():
                time.sleep(4)
                r=requests.get(BASE+day+'/1km/6/'+tile.replace('_','/')+'.png',timeout=60)
                r.raise_for_status()
                with Image.open(io.BytesIO(r.content)) as im:
                    assert im.size==(512,512) and im.format=='PNG'
                    im.verify()
                p.write_bytes(r.content)
            rows.append(dict(day=day,tile=tile,sha256=sha256(p.read_bytes()).hexdigest()))
            if len(rows)%10==0:print(len(rows),day,flush=True)
    export('ship_tiles',rows)
if __name__=='__main__':
    data=candidates()
    print('candidate days',len(data),'times',sum(map(len,data.values())),flush=True)
    images(data)

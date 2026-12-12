"""Check the power of the track gap and VIIRS day pairs. No identification from light."""
from shiplegs import *
from compact import lights, png, BASE, Image, io, requests, time, sha256, sep
from shipcheck import evening,CMR,Point,Polygon
from evidence import export
DAYS=['2018-01-24','2018-01-27','2018-01-29','2018-01-31','2018-02-01','2018-02-02','2018-02-03','2018-02-04']
TILES=['27_60','28_60','27_59','28_59']
def query():
    z=ROOT/'night'/'noaa_windows.json'
    if not z.exists():
        r=requests.get(CMR,params=dict(short_name='VJ102DNB',temporal='2018-01-24T00:00:00Z,2018-02-05T00:00:00Z',
          bounding_box='85.5,-40.5,94.5,-31.5',page_size=500,sort_key='start_date'),timeout=120)
        r.raise_for_status()
        z.write_text(json.dumps([{k:g[k]for k in ('polygons','time_start','title')}for g in r.json()['feed']['entry'] if 14<=int(g['time_start'][11:13])<23]))
    return json.loads(z.read_text())
def acquire():
    rows=[]
    # Each tile image is cached. A possibly missing granule is not a negative observation.
    client=requests.Session()
    for date in DAYS:
        for tile in (TILES if date in DAYS[4:7] else TILES[:2]):
            for platform in ['SNPP','NOAA20']:
                path=png(date if platform=='SNPP' else 'J1_'+date,tile)
                url=BASE.replace('SNPP',platform)+date+'/1km/6/'+tile.replace('_','/')+'.png'
                if not path.exists():
                    time.sleep(3.4)
                    r=client.get(url,timeout=75)
                    r.raise_for_status()
                    with Image.open(io.BytesIO(r.content)) as a:
                        assert a.size==(512,512) and a.format=='PNG'
                        a.verify()
                    path.write_bytes(r.content)
                rows.append(dict(date=date,platform=platform,tile=tile,hash=sha256(path.read_bytes()).hexdigest()))
                print(date,tile,platform,flush=True)
    export('hiatus_inputs',rows)
if __name__=='__main__':
    query()
    acquire()

def pairs():
    name,ts,points,gap,_,_=next(segments())
    i=gap.argmax()
    p,q=points[i:i+2]
    first,last=ts[i:i+2]
    nr=evening()
    jr=query()
    rows=[]
    for day in DAYS:
        def get(src,times):
            out=[]
            for tile in TILES if day in DAYS[4:7] else TILES[:2]:
                z=lights(day if src=='SNPP' else 'J1_'+day,tile,5)
                for rank,(x,y,s,*_) in enumerate(z,1):
                    stamps=[]
                    for rec in times:
                        if rec['time_start'][:10]!=day:continue
                        for poly in rec['polygons']:
                            xy=np.fromstring(poly[0],sep=' ').reshape(-1,2)[:,::-1]
                            if Polygon(xy).covers(Point(x,y)):stamps.append(rec['time_start'][11:16])
                    if stamps:out.append((x,y,rank,s,'|'.join(stamps)))
            return out
        a,b=get('SNPP',nr),get('NOAA20',jr)
        options=[]
        for x,y,k,s,t in a:
            for u,v,j,r,h in b:
                dist=float(sep(x,y,u,v))
                options.append((dist,x,y,k,j,s,r,t,h))
        if options:
            d,x,y,k,j,s,r,t,h=min(options)
            limit=None
            if day in DAYS[4:7]:
                possible=[]
                for tm in t.split('|'):
                    guess=datetime.fromisoformat(day+' '+tm)+timedelta(minutes=3)
                    h1=(guess-first).total_seconds()/3600
                    h2=(last-guess).total_seconds()/3600
                    possible.append(max(float(sep(x,y,*p))/h1,float(sep(x,y,*q))/h2)/1.852)
                limit=min(possible)
            rows.append(dict(day=day,primary_n=len(a),secondary_n=len(b),minimum_km=d,
                        min_kn_from_endpoints=limit,
                        rank1=k,rank2=j,score1=s,score2=r,utc_1=t,utc_2=h,
                        distance_south_km=float(sep(x,y,*SITES[7])),pairs_under10=sum(q[0]<10 for q in options)))
        else:rows.append(dict(day=day,primary_n=len(a),secondary_n=len(b)))
    frame=pd.DataFrame(rows).round(4)
    print(frame.to_string(index=False))
    frame.to_csv(RESULTS/'hiatus.csv',index=False)
if __name__=='__main__':pairs()

"""Seven reconstructed surface routes in a single Greenwich-time frame.

Based on positions from the publicly available Jacobson navigation tables.
Compare against a flight chart and conditional positions. No detection model.
"""
from pathlib import Path
import numpy as np
import shapely as shp
from shapely.geometry import LineString
from ocean_logs import FILES, NAV, navigation
from line_search import CENTER,LINE,NORMAL,intervals,TRACKS
from tracks import START,interp,unit
from drifters import HOWLAND
from moving_line import REF, HOURS, REF_XY, SHIFT
from gaps import MASKS,CLOCK

EPOCH=2*24+20+13/60  # July day x 24, clock in GMT
DIGEST={
 "ITASCA":"3c33e18c503193e7e0a8051c98f07e60b13c1e3893d6fb9e1738772347784fb9",
 "SWAN":"bff12a65cc6f7aeade1ccd3157b8a7e5fe63c0137a33b30ba7d2574bc131bd00",
 "COLORADO":"39e8afcdb3678cc67a5e20d66b4a18902fe2330305fdf1df4ef0fbe2b778d99b",
 "LEX":FILES["LEX"][2],
 "LAMSON":"e717ed41dc74c0202ef69f368a11d7c5ee924c5f576a937a9fed4e79352a197d",
 "DRAYTON":"9d519378d2b9ac00c42ff34e981321ef6bdf539e743edef38fc2cf122d686c20",
 "CUSHING":"c1f36df4070a8326988cb24fd48a8c52a04af23a149a8278853fde0343a37af6",
}
for key,digest in DIGEST.items():
    FILES[key]=("jac.pdf" if key=="ITASCA" else key+".pdf",NAV+key+".PDF",digest)


def raw(k):
    track=navigation(k)
    t=np.array(sorted(track))
    xy=np.array([[track[h][1]-180,track[h][0]] for h in t])*60.
    return np.column_stack([t-EPOCH,xy])


def route(k):
    p=raw(k)
    if k=="ITASCA":
        first=TRACKS["log28"]
        first=first[first[:,0]-REF<p[0,0]-1e-7]
        p=np.vstack([np.column_stack([first[:,0]-REF,first[:,1:]+HOWLAND]),p])
    return p


def audit():
    for k in DIGEST:
        p=route(k)
        t=p[:,0]
        speed=np.linalg.norm(np.diff(p[:,1:],axis=0),axis=1)/np.diff(t)
        print(k,len(p),"time h",round(float(t[0]),1),round(float(t[-1]),1),
              "max gap",round(float(np.diff(t).max()),2),"speed max",round(float(speed.max()),1))
        for j in np.flatnonzero((speed>33)|(np.diff(t)>2.01))[:5]:
            print(" check",p[j:j+2].round(2).tolist())
        print("  closest to Howland",round(float(np.min(np.linalg.norm(p[:,1:]-HOWLAND,axis=1))),2),
              "NM, bbox",np.ptp(p[:,1:],axis=0).round(1))


def legs(track,day=True,limit=HOURS):
    """Clip to survey period and local solar clock, never join over night."""
    t0=max(track[0,0],0)
    t1=min(track[-1,0],limit)
    if t1<=t0:
        return []
    t=np.unique(np.r_[t0,track[(track[:,0]>t0)&(track[:,0]<t1),0],t1])
    pos=interp(track,t)
    if not day:
        return [np.column_stack([t,pos])]
    solar=t+EPOCH+pos[:,0]/900+12
    assert np.all(np.diff(solar)>0)
    out=[]
    for d in range(int(solar[0]//24),int(solar[-1]//24)+1):
        a=max(solar[0],d*24+6)
        b=min(solar[-1],d*24+18)
        if b<=a:
            continue
        start,end=np.interp([a,b],solar,t)
        times=np.r_[start,t[(t>start)&(t<end)],end]
        out.append(np.column_stack([times,interp(track,times)]))
    return out


def shapes(tracks,v,r=7.,day=True,limit=HOURS):
    groups={}
    for k,p in tracks.items():
        lines=[LineString(z[:,1:]-z[:,0,None]*v) for z in legs(p,day,limit)]
        groups[k]=shp.union_all([q.buffer(r,quad_segs=128) for q in lines])
    return groups


def merge(areas):
    return shp.union_all(list(areas.values()))


def later(v):
    from shapely.affinity import translate
    return shp.union_all([translate(MASKS[k],*(-(SHIFT+times.mean())*v)) for k,times in CLOCK.items()])


def sections(g,cross,lo=-200,hi=200):
    return [(max(lo,a),min(hi,b)) for a,b in intervals(g,cross,REF_XY)
            if a<hi and b>lo]


def fmt(g,cross):
    return " ".join(f"{a:.1f}..{b:.1f}" for a,b in sections(g,cross))


def table():
    tracks={k:route(k) for k in DIGEST}
    for desc,v in [("static",np.zeros(2)),("west",unit(270)),
                   ("print",.45*unit(314)),("slow",.277*unit(312))]:
        day=shapes(tracks,v)
        night=shapes(tracks,v,day=False)
        air=later(v)
        for cross in (0,-11):
            print(desc,"offset",cross,"daylight")
            for k,g in day.items():
                print(k,fmt(g,cross))
            for k,g in [("DAY",merge(day)),("24H",merge(night)),
                        ("AIR",air),("DAY+AIR",merge(day)|air),("24H+AIR",merge(night)|air)]:
                print(k,fmt(g,cross))


if __name__=="__main__":
    audit()
    table()

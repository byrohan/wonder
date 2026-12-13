"""Georeference the official Lexington chart and compare areas.

Frame is NM east and north of (0 N, 180 E), using the chart convention of
60 NM/degree. Pixel picks are in the cropped frame documented in LEXINGTON.md.
"""
import csv
from pathlib import Path
import json
import numpy as np
from shapely.geometry import Polygon, box
from shapely import union_all
from shapely.affinity import translate
from tracks import unit
from set_drift import mean, OBS, FLAG, without
from footprint import pct

ROOT = Path(__file__).resolve().parent
DAILY = [11324, 27571, 26050, 29195, 27652, 29764]  # navy p.73
# Plot scale from thin grid lines, away from heavy search boundaries.
CONTROL = np.vstack([
    [[x,70,60*(i-5)] for i,x in enumerate([89,298,510,722,935,1148,1359,1572,1785])],
    [[x,1720,60*(i-5)] for i,x in enumerate([82,295,504,717,928,1142,1353,1567,1777])],
])
PARALLELS = np.vstack([
    [[60,y,60*(6-i)] for i,y in enumerate([73,282,496,710,921,1129,1341,1551,1764])],
    [[1945,y,60*(6-i)] for i,y in enumerate([81,288,503,717,925,1135,1346,1555,1770])],
])


def fit(data):
    X = np.c_[data[:,:2],np.ones(len(data))]
    c=np.linalg.lstsq(X,data[:,2],rcond=None)[0]
    return c, X@c-data[:,2]


def geography(uv):
    xy=np.asarray(uv)
    return np.c_[xy,np.ones(len(xy))] @ np.stack([fit(g)[0] for g in (CONTROL,PARALLELS)],axis=1)


def masks():
    raw=json.loads((ROOT/"masks.json").read_text())
    ans={k:Polygon(geography(v)) for k,v in raw.items()}
    for k,p in ans.items():
        if not p.is_valid:
            raise ValueError(k)
    return ans


def times():
    """Ship hours since start of July 13."""
    def hours(key,hm):
        h,m=divmod(int(hm),100)
        return (int(key[:2])-13)*24+h+m/60
    with (ROOT/"flights.csv").open() as f:
        return {r["key"]:np.array([hours(r["key"],r[x]) for x in ["start","end"]])
                for r in csv.DictReader(f)}


def scenarios():
    def en(z):
        return np.array([z.imag,z.real])
    return {"static":np.zeros(2), "print":.45*unit(314),
            "16 rows":en(mean(OBS)), "drop DR":en(mean(without(FLAG))),
            "NW .75":.75*unit(315), "W 1.0":unit(270), "W 1.5":1.5*unit(270)}


def estimates():
    # Itasca's July 16 noon prediction from the message reproduced on navy p.69.
    # Coordinates in longitude east, latitude north, shifted to dateline-relative NM.
    v=np.array([(179.5,2),(178.25,5),(175.75,5),(177,2)])
    return Polygon((v-[180,0])*60)


def shift_back(p, dt, v):
    return translate(p, *(-dt*np.array(v)))


def audit():
    for name,controls in [("E",CONTROL),("N",PARALLELS)]:
        coef,res=fit(controls)
        print(name,"coefficients",coef,"rms / max abs NM",
              round(np.sqrt(np.mean(res**2)),3),round(np.max(abs(res)),3))
    shapes=masks()
    keys=list(times())
    print("Day    AM    PM   sum   published   % diff   daily union, square NM")
    for i,printed in enumerate(DAILY):
        am,pm=[shapes[k] for k in keys[2*i:2*i+2]]
        total=am.area+pm.area
        print(13+i,*(f"{s:6.0f}" for s in (am.area,pm.area,total,printed)),
              f"{100*(total/printed-1):6.2f}",f"{am.union(pm).area:8.1f}")
    print("Sum of entries, sum of chart polygons, geographic union")
    print(sum(DAILY),round(sum(shapes[k].area for k in keys),1),
          round(union_all([shapes[k] for k in keys]).area,1))
    p=estimates()
    compare=box((175+40/60-180)*60,150,(179+20/60-180)*60,330)
    print("Itasca noon polygon",p.area,"NM^2")
    print("July 16 rectangle from text vs chart (% of prediction)")
    print(pct(compare,p), pct(shapes["16am"]|shapes["16pm"],p))
    print("Hatched gap and approximate squall areas (NM^2)")
    print({k:round(g.area,1) for k,g in shapes.items() if k not in keys})


if __name__=="__main__":
    audit()

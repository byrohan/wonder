"""Distances to open search map proxies. Do not convert these into exclusions."""
from shapely.geometry import Point,shape
from sources import features, LAYER
from geo import projected,load,write_csv,clean

def first(name):
    return clean(projected(shape(features(name)[0]["geometry"])))

def main():
    layers = {
        'oi2025':first("oi-2025-ship"),
        'oi_dec7_2026':first("oi-2026-ship"),
        'oi2018_loiter':load("oi-2018-ship"),
        'steep':load("steep-patches"),
        'sonar_contacts':load("sonar-contacts-2014-17"),
        'mapped':load(LAYER+'all-coverage')
    }
    boundaries={k:g.boundary for k,g in layers.items() if g.geom_type in ('Polygon','MultiPolygon')}
    out=[]
    for v in positions():
        p=projected(Point(v["lon"],v["lat"]))
        d={}
        for k,g in layers.items():
            d[k+"_km"]=round((-boundaries[k].distance(p) if k in boundaries and g.contains(p) else g.distance(p))/1000,4)
        out.append(dict(rank=int(v["rank"]),lon=v["lon"],lat=v["lat"],oi2018_km=v["oi2018_signed_km"],**d))
    write_csv("context.csv",out)

def positions():
    import csv
    with open('results/clearance.csv') as f:
        for row in csv.DictReader(f):
            yield {k:float(row[k]) for k in ("rank","lon","lat","oi2018_signed_km")}

if __name__=="__main__":
    main()

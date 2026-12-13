"""Could seeing Nauru's fixed light have prompted a turn from a direct course?

This isolates the light, separate from the phosphate works or a planned detour.
Use only a geometric line of sight and Allard's law, no terrain or refraction fit.
"""
from math import acos,asin,atan2,cos,degrees,exp,hypot,inf,log,pi,radians,sin,sqrt
import numpy as np
from scipy.optimize import brentq, minimize_scalar

NM=1852.
R=6371008.8/NM
CANDLE=5000.
THRESHOLD=2.e-7
NAURU=(-32/60,166+55/60)
TARGET=(.8067,183.3833)
STATIONS={"DM":(-4-33/60,159+7/60),"decimal":(-4.33,159.7),
          "Nukumanu":(-4.5,159.5),"Lae":(-6.7317,146.9967)}


def xyz(pos):
    a,b=map(radians,pos)
    return np.array([cos(a)*cos(b),cos(a)*sin(b),sin(a)])


def distance(a,b):
    # Chord form is stable for nearby points.
    return 2*R*asin(min(1,np.linalg.norm(xyz(a)-xyz(b))/2))


def segment(a,b):
    u,v,w=map(xyz,(a,b,NAURU))
    n=np.cross(u,v)
    n/=np.linalg.norm(n)
    e=np.cross(n,u)
    length=distance(a,b)
    x=R*atan2(e@w,u@w)
    foot=min(length,max(0.,x))
    sep=R*acos(np.clip((u*cos(foot/R)+e*sin(foot/R))@w,-1.,1.))
    # Separate scalar minimization of the spherical interpolation.
    def f(t):
        p=sin((1-t)*length/R)*u+sin(t*length/R)*v
        return 2*R*asin(np.linalg.norm(w-p/np.linalg.norm(p))/2)
    check=min(f(0),f(1),minimize_scalar(f,bounds=(0,1),method="bounded").fun)
    assert abs(sep-check)<1e-6
    return sep,foot,length


def required(d,visibility=inf,threshold=THRESHOLD):
    """Intensity [cd] at given range and meteorological visibility [NM]."""
    return threshold*(NM*d)**2*exp(log(20.)*d/visibility)


def luminous(visibility=inf,threshold=THRESHOLD,intensity=CANDLE):
    upper=sqrt(intensity/threshold)/NM
    if visibility==inf:
        return upper
    return brentq(lambda d:required(d,visibility,threshold)-intensity,0,upper)


def necessary_visibility(d,threshold=THRESHOLD):
    if required(d,inf,threshold)>=CANDLE:
        return inf
    return d*log(20)/log(CANDLE/required(d,inf,threshold))


def ranges(path):
    legs=[segment(a,b) for a,b in zip(path,path[1:])]
    return min(z[0] for z in legs),sum(z[2] for z in legs)


def geometrical(height,aircraft=8000.):
    # Flat-tangent horizon on a sphere, no atmospheric refraction.
    return sum(R*acos(R/(R+h*.3048/NM)) for h in (height,aircraft))


def main():
    print("Source 5000 cd, threshold 0.2 microlux. No attenuation",luminous())
    print("Aircraft 8000 ft, geometric horizon NM",
          [(height,round(geometrical(height),2)) for height in (0,200,560,5600)])
    for v in (10,20,40,60,80,100,150,200,inf):
        print("Visibility",v,"NM; range %.2f NM"%luminous(v),
              "cd at 60 and 90 NM",*(round(required(d,v)) for d in [60,90]))
    print("inverse at 34 statute miles and 34 NM",
          *(round(necessary_visibility(d),2) for d in [34*1609.344/NM,34]))
    for name,start in STATIONS.items():
        d,u,length=segment(start,TARGET)
        print(name,"nearest %6.2f NM, %.1f NM along, %.1f NM total"%(d,u,length),
              "cd needed at infinite visibility",round(required(d)),
              "lateral shortfall %.2f NM"%(d-luminous()))
    print("Route south of island | minimum NM | added NM | required visibility NM | cd at V=40 NM")
    start=STATIONS["DM"]
    for s in (30,45,60,75,90,120):
        way=(NAURU[0]-s/60,NAURU[1])
        d,dist=ranges([start,way,TARGET])
        print(s,round(d,2),round(dist-distance(start,TARGET),2),
              round(necessary_visibility(d),2),round(required(d,40)))
    print("Necessary visibility for dimmer eye thresholds (more sensitive)")
    for level in (2e-7,1e-7,5e-8,1e-8):
        print(level,"lux",*(round(necessary_visibility(d,level),2)
                            for d in (60,90,segment(start,TARGET)[0])))
    # A ball around the direct segment cannot meet a light centred off it
    # unless radius + detection range >= minimum distance (triangle inequality).
    for v in (40,100,inf):
        d=segment(start,TARGET)[0]
        print("Minimum prior cross-track departure, NM",v,round(d-luminous(v),2))
    assert all(segment(a,TARGET)[0]>luminous() for a in STATIONS.values())


if __name__=="__main__":
    main()

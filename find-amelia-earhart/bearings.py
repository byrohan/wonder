"""Independent numerical check of Wonder R1 using geodesic circles (pyproj)."""
import numpy as np
from pyproj import Geod

# lon,lat in degrees east and north. Same island proxies as R1.
M = (-177.38,28.21)
W = (166.618,19.291)
H = (-176.62,.81)
G = (-174-32/60,-4-40/60)


def discrepancy(g, observer, target, bearing):
    lon,lat = target
    a = g.inv(np.full_like(lon,observer[0],dtype=float), np.full_like(lat,observer[1],dtype=float),
              lon,lat)[0]
    # DF axes are modulo 180. Positive and reciprocal produce the same residual.
    return np.abs(np.remainder(np.asarray(a)-bearing+90,180)-90)


def circle(g, r, az):
    lons, lats, _ = g.fwd(np.full_like(az, H[0]),np.full_like(az, H[1]), az,
                          np.full_like(az, 1852.*r))
    return lons,lats


def search(g,r):
    az = np.arange(0.,360.,0.1)
    for step in [0.1, 0.001, 0.00001, 0.0000001]:
        xy = circle(g,r,az)
        em = discrepancy(g,M,xy,201)
        ew = discrepancy(g,W,xy,144)
        i = np.argmin(np.maximum(em,ew))
        optimum = em[i], ew[i], xy[1][i], xy[0][i]
        # Check whether the global Midway minimum alone controls the result.
        assert np.argmin(em)==i and em[i]>ew[i]
        az = az[i]+np.arange(-100,101)*step/100
    return np.array(optimum)


def main():
    print("r NM | Midway abs err, Wake abs err, lat, lon (degrees)")
    for label,g in (("sphere",Geod(a=6371008.8,f=0)),("WGS84",Geod(ellps="WGS84"))):
        print(label)
        for r,expected in [(250,13.576),(350,9.905),(400,8.054)]:
            values = search(g,r)
            print(r, *(f"{v:.6f}" for v in values))
            if label=="sphere":
                assert abs(expected-values[0]) < .00051
        print("Gardner",*[round(float(discrepancy(g,o,G,a)),6) for o,a in [(M,201),(W,144)]])
    print("Midway 0638 to Honolulu entry 1225, minutes:",(12*60+25)-(6*60+38))


if __name__ == "__main__":
    main()

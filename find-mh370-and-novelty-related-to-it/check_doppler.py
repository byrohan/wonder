"""Independent R2 check by differencing geometric slant ranges.

Ref: V. Lyne (2024), Journal of Navigation, Eq. 2,
https://doi.org/10.1017/S0373463324000262 .
This isolates a projection, not the full BFO or a model of the terminal flight.
"""
from math import radians, sin, cos, tan, hypot
from itertools import product

HZ_PER_MPS=1_646_652_500/299_792_458

def compare(speed_kmh,elev_deg,descent_deg,bearing_deg,ground):
    """Satellite lies north, bearing of aircraft measured clockwise from north."""
    v=speed_kmh/3.6
    e,d,a=map(radians,[elev_deg,descent_deg,bearing_deg])
    horizontal=v if ground else v*cos(d)
    down=horizontal*tan(d)
    north,up=38e6*cos(e),38e6*sin(e)
    def slant(t,vertical):
        return hypot(horizontal*t*sin(a),north-horizontal*t*cos(a),up+vertical*t)
    def shift(vertical):
        return HZ_PER_MPS*(slant(-1,vertical)-slant(1,vertical))/2
    geom=shift(down)-shift(0)
    exact=-HZ_PER_MPS*down*sin(e)
    # Literal Eq. 2 minus its own level-flight term. Either convention for
    # the speed magnitude forces a zero at 90 degrees by the last cosine.
    literal=HZ_PER_MPS*v*(cos(e-d)-cos(e))*cos(a)
    return geom,exact,literal

if __name__=="__main__":
    for ground in (False,True):
        print("829 km/h treated as", "ground speed" if ground else "path speed")
        print("heading difference, numerical vertical Hz, analytical Hz, literal Eq 2 change Hz")
        for angle in (0,90,180):
            print(angle,*[round(v,6) for v in compare(829,38.8,25,angle,ground)])
        grid=product([350,650,829,1000],[20,38.8,55,70],[0,5,25,40],range(0,360,5))
        values=[compare(*k,ground) for k in grid]
        error=max(abs(x-y) for x,y,_ in values)
        print(len(values),"finite difference tests, max deviation (Hz)",error)
        assert error<1e-5

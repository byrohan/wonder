"""R8 conditional range by explicit enumeration of physically linked vertices.

No probability model. This tests the arithmetic under the stated assumptions.
See Holland (https://arxiv.org/html/1702.02432), Sections IV-V.
"""
from itertools import product
from math import sin,radians
from geo import write_csv

def result(cold,spread,extra):
    # The cold-start polygon has feasible vertices (17,17), (23,17),
    # (136,130), (130,130). The predicted-minus-measured residual bounds
    # are applied to both bursts. The nuisance is differential.
    startup=[(17,17),(23,17),(136,130),(130,130)] if cold else [(0,0)]
    grid=product([260,260+spread],[-28,18],[260,260+spread],[-28,18],startup,[-extra,extra])
    changes=[]
    for base1,e1,base2,e2,(s1,s2),n in grid:
        # Observed final BFOs 182 Hz and -2 Hz
        first=base1+s1-182-e1
        second=base2+s2-(-2)-e2
        changes.append(second-first+n)
    per_g=1_646_652_500/299_792_458*sin(radians(38.8))*8.027*9.80665
    lo,hi=min(changes),max(changes)
    return dict(cold=cold,level_width_hz=spread,extra_hz=extra,min_hz=round(lo,4),max_hz=round(hi,4),
                min_g=round(lo/per_g,6),max_g=round(hi/per_g,6))

if __name__=='__main__':
    results=[result(*s) for s in [(False,20,0),(True,20,0),(True,25.4,2),(True,25.4,10)]]
    for r in results:
        print(r)
    write_csv('acceleration.csv',results)

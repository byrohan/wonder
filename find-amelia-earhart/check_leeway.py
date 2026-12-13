"""Remove the six-hour interpolation assumption for the extra wind term."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from dataclasses import dataclass
from search_leeway import Region, SAMPLE, SOURCES, COEF, definition, histories, interp, shares, END


@dataclass
class Shift:
    w: object
    ts: object
    offset_grid: object

    def offset(self,t):
        return self.w.offset(t)+interp(t,self.ts,self.offset_grid)


def main():
    d=np.genfromtxt('out/lee.csv',names=True,dtype=None,delimiter=',',encoding='utf8')
    root=Region()
    for site in SAMPLE:
        z=[w for w in root.select(site) if w.drogue==1 and not w.reason]
        start=definition(site)[1]
        ts=np.linspace(start,END,1+int(np.ceil(60*(END-start))))
        curves=histories(site,ts)
        print(site,len(z),'input tracks')
        for name in SOURCES:
            integrated=cumulative_trapezoid(curves[name],ts,axis=0,initial=0)
            counts=[]
            maxdiff=[]
            for c in COEF:
                rows=d[(d['site']==site)&(d['source']==name)&(d['pct_wind']==round(c*100))]
                assert np.array_equal(rows['uid'],[x.uid for x in z])
                fine=np.array([shares(site,Shift(w,ts-start,c*integrated))[1] for w in z])
                counts.append(int(np.sum(fine>=90)))
                maxdiff.append(float(abs(fine-rows['mid']).max()))
                if name=='fixed300':
                    assert maxdiff[-1]<1.e-5
                if c==.03:
                    print(name,'3% count flips',int(np.sum((fine>=90)!=(rows['mid']>=90))),
                          'mean abs change',float(abs(fine-rows['mid']).mean().round(4)))
            print(name,'1 min counts',counts,'peak abs change by coefficient',np.round(maxdiff,2))


if __name__=='__main__':
    main()

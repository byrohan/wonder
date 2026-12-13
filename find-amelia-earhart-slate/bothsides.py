"""Look for a range-direction dip after both raw peaks from spot.py."""
from project import Line,register
import numpy as np


def test(x,p,s,count,width):
    centres=np.arange(count//2,len(x.a)-count//2,count)
    centres=centres[abs(centres-p)>12]
    centres=np.r_[p,centres]
    stacks=x.a[:,s-384:s+384][centres[:,None]+np.arange(count)-count//2].mean(1)
    base=stacks[:,64:304].mean(1)
    def score(forward):
        # Compare the same sets of intervals on the near and far sides.
        starts=np.arange(32,257,8)
        indices=384+forward*(starts[:,None]+np.arange(width))
        means=stacks[:,indices].mean(2)
        best=means.min(1)
        return best,starts[means.argmin(1)]
    far,loc=score(1)
    near,_=score(-1)
    for name,ref in [('pre',base),('mirror',near)]:
        ratio=20*np.log10(far/ref)
        print(x.uid,count,width,name,'start',loc[0],'dB',round(ratio[0],3),
              'controls lower',sum(ratio[1:]<ratio[0]),'of',len(ratio)-1)


if __name__=='__main__':
    register()
    at=[]
    for uid,ping,sample in [(355607,88740,4198),(355624,123888,3923)]:
        x=Line(uid,channel=0)
        p=int(np.flatnonzero(x.ping==ping)[0])
        at.append(x.t[p])
        print(uid,'t',x.t[p],x.heading[p],x.alt[p],x.interval[p])
        for count in [3,5,7]:
            for width in [48,80,112]:test(x,p,sample,count,width)
    print('separation s',at[1]-at[0])

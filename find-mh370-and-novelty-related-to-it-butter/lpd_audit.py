"""Compare display indicators near the four R6 segments with adjacent bands."""
from quality_control import features,segments,G,project,dist_r6
from grid import open_all,take
from visibility import R
import pandas as pd
import numpy as np
def lines():
    data=open_all(); rec=[]
    for n,(a,b,c,d) in enumerate(segments,1):
        head,_,length=G.inv(a,b,c,d)
        nt=int(np.ceil(length/5))
        for k in range(0,nt,400):
            t=(np.arange(k,min(nt,k+400))+.5)/nt
            for off in [-600,-300,-150,0,150,300,600]:
                xx,yy,dd=np.broadcast_arrays((a+t*(c-a))[:,None],(b+t*(d-b))[:,None],off+np.arange(-100,101,5))
                x,y,_=G.fwd(xx.ravel(),yy.ravel(),np.full(xx.size,head+90),dd.ravel().astype(float))
                z={s:take(im,x,y) for s,im in data.items()}
                rec.append(dict(segment=n,offset_m=off,n=len(x),**{s:int(((v>0)&(v<256)).sum()) for s,v in z.items()},another=int(((z['auv']>0)|(z['tow']>0)|(z['dhj']>0)).sum())))
    r=pd.DataFrame(rec).groupby(['segment','offset_m']).sum().reset_index()
    r.to_csv(R/'lpd_samples.csv',index=False)
    print(r.groupby('offset_m').sum().to_string())
def audit():
    rows=[]; gp=[]
    for off in [0,10]:
        u=features('gp',off)
        u=u[u.valid==400].copy()
        s,t=project(u.lon.values,u.lat.values)
        for shift in [-300,-150,0,150,300]:
            d=dist_r6(s,t-shift)
            for name,m in [('control',d<=100),('sides',(d>=400)&(d<=1000))]:
                v=u[m]
                rows.append(dict(offset_px=off,shift_m=shift,area=name,tiles=len(v),flat=(v.unique==1).sum(),
                                low=((v.span<=10)&(v.gradient<=3)).sum(), strict=((v.span<=6)&(v.gradient<=2)).sum(),
                                med_span=v.span.median(),med_diff=v.gradient.median()))
        for name,loc in [('Z2L6',abs(t)<=1000),('other',abs(t)>1000)]:
            v=u[loc]
            gp.append(dict(corridor=name,offset_px=off,tiles=len(v),flat=(v.unique==1).sum(),flat243=((v.unique==1)&(v['mode']==243)).sum(),low=((v.span<=10)&(v.gradient<=3)).sum()))
    pd.DataFrame(gp).to_csv(R/'z2l6.csv',index=False)
    df=pd.DataFrame(rows)
    print(df.round(3).to_string(index=False));df.to_csv(R/'lpd_test.csv',index=False,float_format='%.5f')
if __name__=='__main__':
    audit()
    lines()

"""Did the surface-to-1,000-ft transfer work at Howland itself in 1937?

No data here were used to calibrate the station regression. The 20CR
reference pairs and dates follow Wonder R286. PDF page numbers are 1-based.
"""
from sources import fetch
from profile_check import BLACK,ROT,en,verify
from crosswind import full,fit,held
import numpy as np
import pymupdf
import argparse,csv

# Date (month/day), MSG number and page, surface, 1,000 ft, 8,000 ft.
# Keep the original numerical speed and test two possible units.
ROWS=[
 (618,7,30,'ESE11','ESE10','ENE12'),(621,7,39,'E22','ESE16','ESE14'),
 (624,7,50,'E15','ESE27','ESE26'),(625,7,54,'E10','ESE12','E14'),
 (626,7,60,'NNE6','NNE7','ENE10'),(627,7,62,'E7','NE3','NE8'),
 (628,7,66,'SSE9','SSE13','SE17'),(629,7,70,'E11','ESE16','E19'),
 (630,7,80,'E13','ENE14',None),(701,8,6,'ENE14','ENE18',None),
]
ROSE=np.array([[-11.9758,.6023],[-14.6382,1.5116],[-13.713,-.7233],[-11.8208,.2984],
               [-9.4291,-.1081],[-9.9232,1.7735],[-11.7913,2.278],[-13.8568,1.723],
               [-14.0188,1.8209],[-14.9218,.4357],[-14.2886,-.5812]])
AXES='N NNE NE ENE E ESE SE SSE S SSW SW WSW W WNW NW NNW'.split()


def vector(code):
    if code is None:return np.full(2,np.nan)
    direction=code.rstrip('0123456789')
    return en(np.array([AXES.index(direction)*22.5,float(code[len(direction):])]))


def reported():
    docs={k:pymupdf.open(fetch(f'radio/MSG{k}.PDF')) for k in [7,8]}
    obs=[]
    for day,num,i,s,l,h in ROWS:
        row=' '.join(docs[num][i-1].get_text().split())
        key=f'SUR {s} '+('1000 ' if day==630 else '1')+l
        assert key in row,(day,key)
        if h:assert '8'+h in row
        obs.append([vector(s),vector(l),vector(h)])
    obs.append([*en(BLACK[:2]),[np.nan,np.nan]])
    return np.array(obs)


def run(path):
    verify()
    a=full()
    y=a[:,7:9]
    data=reported()
    rows=[]
    for k in [1.,1609.344/1852]:
        s,t,h=(data*k).transpose(1,0,2)
        q=fit(a[:,5:7],y,s)
        r=fit(a[:,9:11],y,h)
        b=fit(a[:,[5,6,9,10]],y,np.c_[s,h])
        methods=dict(reanalysis=ROSE,surface=s,trained=q,upper=h,trainedHigh=r,trainedBoth=b)
        for name,p in methods.items():
            delta=(p-t)@ROT.T
            for count in [8,10,11]:
                if not np.isfinite(delta[:count]).all():continue
                rms=np.sqrt((delta[:count]**2).mean(0))
                print(round(k,4),name,count,'s,b rms and bias',rms.round(3),delta[:count].mean(0).round(3))
            for day,real,x,d in zip([u[0] for u in ROWS]+[702],t,p,delta):
                if np.isfinite(d).all():rows.append([day,k,name,*(real@ROT.T),*(x@ROT.T),*d])
        # Omit one date at a time. This is descriptive on ten small,
        # temporally correlated cases, including exceptional June 24.
        for name,p in [('trained',q),('surface',s)]:
            z=((p-t)@ROT[1])[:10]**2
            base=((ROSE-t)@ROT[1])[:10]**2
            leave=np.sqrt((z.sum()-z)/9)-np.sqrt((base.sum()-base)/9)
            print('relative',name,'lower absolute b error',sum(z<base),'of 10',
                  'omit-one RMS differences',np.round(leave,2),'July2 actual estimated reanalysis',
                  np.round(np.stack([t[-1],p[-1],ROSE[-1]])@ROT.T,2).tolist())
    if path:
        with open(path,'w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['date','scale','method','obs_s','obs_b','pred_s','pred_b','error_s','error_b'])
            w.writerows(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    run(p.parse_args().csv)

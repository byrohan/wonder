"""Measure whether the appendix diagrams can distinguish the two Fugro vessels."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from mission_fit import SITES,local,get,sim,apply,pointset,getfit,crosswalk,PAIRS
from bathymap import solve,extent
from sources import features,OUT
from scipy.ndimage import map_coordinates

def fit_one(job):
    p,threshold,region=job
    a=get(p,1 if p==229 else 0)
    start=[197.,232.,.60,.125] if p==229 else [145.,256.,.507,.104]
    z,err=solve(a,start,4,threshold,region)
    return dict(page=p,threshold=threshold,region=region,x=z[0],y=z[1],u=z[2],v=z[3],loss=err)

def calibrate():
    a=get(229,1)
    channel=a[:,:,1].astype(float)-a[:,:,0]
    def diff(xy):
        return map_coordinates(channel,xy.T[::-1],order=1,mode='constant',cval=np.nan)
    fits=pd.read_csv(OUT/'vessel_fits.csv')
    pts=[]
    for z in features('sonar-contacts-2014-17'):
        p=z['properties']
        if p['system'].startswith('Fugro') and 'deep-tow' in p['system']:
            x,y=z['geometry']['coordinates'][:2]
            pts.append(dict(id=p['contact_id'],block=p['block'],vessel=p['system'].split(',')[0].split()[1],x=x,y=y))
    df=pd.DataFrame(pts)
    assert len(df)==34
    xy=local(df.x.values,df.y.values)
    table=[]
    for f in fits[fits.page==229].itertuples():
        raw=np.array([f.x,f.y,f.u,f.v])
        q=apply(xy,raw)
        rgb=diff(q)
        assert np.all(np.isfinite(rgb))
        match=(rgb>0)==(df.vessel=='Discovery')
        r=diff(raw[:2].reshape(1,2))[0]
        row=dict(threshold=f.threshold,region=f.region,site_green_minus_red=r,
                 correct=int(match.sum()),correct_discovery=int(match[df.vessel=='Discovery'].sum()),
                 correct_equator=int(match[df.vessel=='Equator'].sum()))
        if f.threshold==183 and f.region=='all':
            for rad in [0,1,2,3,5]:
                dx,dy=np.meshgrid(np.arange(-rad,rad+1),np.arange(-rad,rad+1))
                rr=np.hypot(dx,dy)<=rad
                vals=diff(raw[:2]+np.column_stack([dx[rr],dy[rr]]))
                print('radius (px)',rad,'green and red votes',np.sum(vals>0),np.sum(vals<0))
            df['pixel_x'],df['pixel_y']=q.T
            df['green_minus_red']=rgb
            df['match']=match
        table.append(row)
    df.to_csv(OUT/'vessel_contacts.csv',index=False,float_format='%.6f')
    score=pd.DataFrame(table)
    score.to_csv(OUT/'vessel_scores.csv',index=False,float_format='%.6f')
    print(score.round(1).to_string(index=False))
    print(pd.crosstab(df.block,[df.vessel,df.match]))

def check_auv():
    # The first candidate at x=0 would be an unmatched map edge. Exclude
    # automatically by trimming the largest outlier in the first fit.
    s,t=crosswalk(PAIRS)
    residual=np.linalg.norm(PAIRS[:,:2]@s+t-PAIRS[:,2:],axis=1)
    good=np.delete(PAIRS,np.argmax(residual),axis=0)
    s,t=crosswalk(good)
    score=np.sqrt(np.mean(np.sum((good[:,:2]@s+t-good[:,2:])**2,axis=1)))
    print('cross-map RMS',score,'px')
    a=get(230,0)
    xy,n=pointset()
    base,raw_loss=getfit(xy,n,a,k=40,region='south',bounded=False)
    print('unbounded southern transfer scale (pixels/km)',np.hypot(*base[2:]))
    rows=[]
    for k in [30,40,50,60]:
        for reg in ['all','south','omit']:
            z,loss=getfit(xy,n,a,k=k,region=reg)
            x,y=z[:2]@s+t
            rows.append(dict(threshold=k,region=reg,x=z[0],y=z[1],u=z[2],v=z[3],loss=loss,tow_x=x,tow_y=y,
                             crosswalk_rms=score))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'vessel_transfer.csv',index=False,float_format='%.7f')
    print('transfer limits',df[['tow_x','tow_y']].agg(['min','max']))

def main():
    extent()
    # Avoid concurrent access to the same PyMuPDF document.
    jobs=[(p,t,r) for p in [229,230] for t in [165,175,183,190,195] for r in ['all','east','west']]
    rows=[]
    for job in jobs:
        z=fit_one(job)
        rows.append(z)
        print(z,flush=True)
    pd.DataFrame(rows).to_csv(OUT/'vessel_fits.csv',index=False,float_format='%.9f')
    calibrate()
    check_auv()

if __name__=='__main__':
    main()

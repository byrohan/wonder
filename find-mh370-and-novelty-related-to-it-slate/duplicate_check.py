"""Extend the independent R170 area and R172 drifter audits to Indigo R173/R175."""
import numpy as np
import pandas as pd
from sar import R,sh,merged,layers,area
from buoy_search import fixes,in_mapped_area


def main():
    g,t,d=merged()
    obs=fixes()
    obs=obs[(obs.time>=10)&(obs.time<52)].copy()
    obs['day']=obs.time.astype(int)+1
    obs['hour']=(obs.time%1*24).astype(int)
    print('fixes',len(obs),'with days',sum(obs.day.isin(g)))
    a,b=[sh.union_all([v[k] for v in g.values()]) for k in range(2)]
    delta=a.symmetric_difference(b)
    print('overall union',area(a),area(b),'deg² difference',delta.area,'sum of daily differences',t.extra_km2.sum())
    assert delta.area<1e-10
    repeat=set(d.repeated_fid)
    hits=[]
    for day,q in obs.groupby('day'):
        if day not in g:continue
        p=q[['longitude','latitude']].to_numpy()
        yes=np.array([sh.intersects_xy(k,*p.T) for _,k in layers()[day]])
        ids=np.array([fid for fid,_ in layers()[day]])
        for j in np.where(yes.any(0))[0]:
            r=q.iloc[j]
            chosen=ids[yes[:,j]].tolist()
            dist=in_mapped_area(p[j:j+1],g[day][1])[0]
            keep=bool(set(chosen)-repeat)
            assert keep==(dist>0)
            hits.append(dict(day=day,hour=r.hour,ID=r.ID,fids=','.join(map(str,chosen)),
                retained=int(keep),inside_first_km=dist))
    out=pd.DataFrame(hits)
    out.to_csv(R/'duplicate_control.csv',index=False,float_format='%.6f')
    print('hits',len(out),'retained',out.retained.sum())
    print(out[(out.day==31)&(out.ID=='101655')].to_string(index=False))


if __name__=='__main__':main()

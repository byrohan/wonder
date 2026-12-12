"""Take the 15-day real-buoy estimator to the published shell profile as a stress test."""
from realtest import *
def run():
    out=[];mins=[]
    d=isotope()[0];sel=d['days2-25']<=15
    days=d.loc[sel,'days2-25'].to_numpy(int)
    y=d.loc[sel,'temp'].to_numpy()
    for year in range(2013,2018):
        pts=gridpaths(year)
        for name,o in [('CRW',night(year,[])),('OISST',ocean(year))]:
            for kind in ['stationary','current']:
                p=pts if kind=='current' else np.broadcast_to(pts[:,:1,:],pts.shape)
                temp=o((np.arange(16),p[:,:,1],p[:,:,0]))
                valid=np.isfinite(temp).all(axis=1)
                xy=p[valid,0]
                e=temp[valid][:,days]-y
                for metric,rms in [('first15',np.sqrt((e*e).mean(1))),('centred',e.std(1))]:
                    order=np.argsort(rms)
                    a=xy[order[:20]]
                    cen=a.mean(0)
                    out.append(dict(year=year,source=name,motion=kind,metric=metric,
                              lon=round(cen[0],3),lat=round(cen[1],3),min=round(rms[order[0]],4),
                              cutoff=round(rms[order[19]],4),num_distinct_1deg=len(np.unique(np.floor(a),axis=0)),
                              farthest_from_mean=round(float(np.max(closest(*a.T,*cen))),1)))
                    if year==2015:
                        for rank,j in enumerate(order[:80],1):
                            mins.append(dict(source=name,motion=kind,metric=metric,rank=rank,lon=xy[j,0],lat=xy[j,1],
                                             rms=round(rms[j],5)))
    export('early',out);export('early_candidates',mins)
    print(pd.DataFrame(out).query('year==2015').to_string(index=False))
if __name__=='__main__':run()

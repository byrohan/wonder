"""Compare vessel buffers with public progress shading on the 2018 Site 1 charts."""
from ship_tracks import in_region,geoms
from progress_maps import fit,tint,LIMITS,PROJ,SITES as ORIGIN
from geo import write_csv
import shapely as sh
import numpy as np

def main():
    rows=[]
    d=in_region('2018')
    for update,until in [(10,'2018-04-02'),(18,'2018-05-28')]:
        eligible=d[(d.mid>='2018-01-22')&(d.mid<until)]
        tr,_=fit(update)
        images={}
        for k in LIMITS:
            r,c=np.where(tint(update,k))
            x,y=tr*(c,r)
            images[k]=sh.points(x,y)
        for speed in [3,5,7,99]:
            lines=geoms(eligible[eligible.sph<speed],PROJ)
            tree=sh.STRtree(lines)
            D=lambda p:tree.query_nearest(p,return_distance=True,all_matches=False)[1]/1000.
            north=D(ORIGIN[6])[0]
            for limit,px in images.items():
                v=D(px)
                assert len(v)==len(px)
                rows.append(dict(update=update,threshold=limit,speed_kn=speed,segments=len(lines),
                    samples=len(v),median_km=round(np.median(v),3),
                    p90_km=round(np.percentile(v,90),3),p95_km=round(np.percentile(v,95),3),
                    **{'within_'+str(k)+'km':round(float(np.mean(v<=k)),5)
                        for k in [2.5,5,10,15,20,25,30]},
                    center_km=round(north,3),at_least_as_far=round(float(np.mean(v>=north)),5)))
        print(update,'completed',flush=True)
    write_csv('ship_reference.csv',rows)

if __name__=='__main__':
    main()

"""Shift predictions by observed residuals, paired by instrument, as a stress test."""
from crossdate import *
from footprints import LAEA


def residuals():
    c=catalogue('pan')
    target=project(sh.segmentize(strip_polys(c)[1],.001))
    d=sweep(0)
    q=pd.read_csv(R/'drifters.csv',dtype={'id':str})
    q=q.query("state=='on' and depth==15 and add_pct==0 and t0==21.25 and t1==24.25")
    assert len(q)==30
    rows=[]
    for instrument,g in q.groupby('id'):
        e=d.copy()
        for b in g.itertuples():
            direction,_,m=WGS.inv(b.pred_lon,b.pred_lat,b.end_lon,b.end_lat)
            # Copy the WGS84 azimuth and distance to the predicted position.
            x,y,_=WGS.fwd(d[b.model+'_lon'].to_numpy(),d[b.model+'_lat'].to_numpy(),
                           np.full(len(d),direction),np.full(len(d),m))
            pts=project(sh.points(np.stack((x,y),axis=-1)))
            e[b.model+'_km']=(sh.distance(pts,target)-sh.distance(pts,target.boundary)*sh.contains(target,pts))/1e3
        e['worst_km']=e[['glob_km','g12_km']].max(axis=1)
        s=summarize(e)
        s['instrument']=instrument
        rows.append(s)
    a=pd.concat(rows,ignore_index=True)
    a.to_csv(R/'apr01_residuals.csv',index=False,float_format='%.5f')
    print(a.groupby('photo').agg({'min_glob_km':'min','min_g12_km':'min','min_worst_km':'min',
          'inside_glob':'sum','inside_g12':'sum','inside_both':'sum'}).to_string())
    print(a[a.inside_both>0].to_string(index=False))


if __name__=='__main__':
    residuals()
